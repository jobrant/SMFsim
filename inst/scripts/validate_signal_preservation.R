#!/usr/bin/env Rscript

# validate_signal_preservation.R
#
# Does normalization keep a real, local difference between two conditions?
# Takes two real groups and a set of sites where a difference is expected
# (for example binding sites of a factor that was depleted in one group),
# and compares the group difference at those sites with the difference at
# all other sites, in raw data and after SMFnorm with and without its
# between-group step.
#
# A site is "target" when it lies within `window` bp of a summit in the
# BED file. For each arm the script reports
#   - the mean group difference (A - B) at target and at other sites, and
#     their contrast, which is the local signal net of any global shift;
#   - the same per summit (summits with at least `min_sites` sites), with
#     the correlation of per-summit differences between raw and each arm.
#
# Usage, from the manuscript root:
#   Rscript SMFsim/inst/scripts/validate_signal_preservation.R \
#       <group_A> <group_B> <summits.bed[.gz]> <out_dir> [window] [chr_pattern]
# window defaults to 100 bp. The data are those named by SMFSIM_DATA_DIR and
# SMFSIM_SAMPLE_SHEET.
#
# Outputs under out_dir:
#   signal_site_summary.csv    one row per arm: target, other, contrast
#   signal_sample_levels.csv   per sample and arm: mean rate at target and
#                              other sites
#   signal_per_summit.csv      per summit and arm: sites and mean difference
#   signal_summit_summary.csv  one row per arm: per-summit statistics

if (requireNamespace("devtools", quietly = TRUE) && file.exists("SMFsim/DESCRIPTION")) {
    suppressMessages(devtools::load_all("SMFsim/", quiet = TRUE))
} else {
    library(SMFsim)
}
suppressMessages({
    library(data.table)
    library(GenomicRanges)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4)
    stop("Usage: validate_signal_preservation.R <group_A> <group_B> ",
         "<summits.bed> <out_dir> [window] [chr_pattern]", call. = FALSE)
group_A <- args[1]
group_B <- args[2]
summit_file <- args[3]
out_dir <- args[4]
window <- if (length(args) >= 5) as.integer(args[5]) else 100L
min_sites <- 5L
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cfg <- parse_args(character(0))
if (length(args) >= 6) cfg$chr_pattern <- args[6]

# --- Data and arms -----------------------------------------------------------
real <- load_real_data(cfg, group_A, group_B)
norm_params <- function(between) list(
    within_alpha = 1.0, between_alpha = 1.0,
    min_coverage = cfg$min_coverage %||% 10, rate_between_groups = between)
arms <- list(
    raw = run_all_methods_real(real, methods = "raw")$raw$data,
    `SMFnorm` = run_all_methods_real(
        real, methods = "SMFnorm", SMFnorm_params = norm_params(TRUE))$SMFnorm$data,
    `SMFnorm within only` = run_all_methods_real(
        real, methods = "SMFnorm", SMFnorm_params = norm_params(FALSE))$SMFnorm$data)
stopifnot(all(vapply(arms, length, integer(1)) >= 2))

# Each arm is a list of two groups, each a list of per-sample tables with
# chr, pos and rate, all on the same sites in the same order.
sites <- arms$raw[[1]][[1]][, .(chr = sub("^chr", "", as.character(chr)), pos)]
rate_matrix <- function(group) {
    for (dt in group) stopifnot(nrow(dt) == nrow(sites), all(dt$pos == sites$pos))
    m <- do.call(cbind, lapply(group, `[[`, "rate"))
    colnames(m) <- sub("^allc_", "", names(group))
    m
}

# --- Target sites ------------------------------------------------------------
summits <- fread(summit_file, header = FALSE, select = 1:2,
                 col.names = c("chr", "pos"))
summits[, chr := sub("^chr", "", chr)]
summits <- unique(summits[chr %in% unique(sites$chr)])
summits[, summit := sprintf("%s:%d", chr, pos)]
site_gr <- GRanges(sites$chr, IRanges(sites$pos, width = 1))
summit_gr <- GRanges(summits$chr, IRanges(summits$pos - window, summits$pos + window))
hit <- findOverlaps(site_gr, summit_gr, select = "first")
target <- !is.na(hit)
message(sprintf("%d sites; %d within %d bp of %d of %d summits", nrow(sites),
                sum(target), window, uniqueN(hit[target]), nrow(summits)))

# --- Summaries ---------------------------------------------------------------
site_rows <- list(); sample_rows <- list(); summit_rows <- list()
for (a in names(arms)) {
    A <- rate_matrix(arms[[a]][[1]])
    B <- rate_matrix(arms[[a]][[2]])
    d <- rowMeans(A) - rowMeans(B)
    se <- function(x) stats::sd(x) / sqrt(length(x))
    site_rows[[a]] <- data.table(
        arm = a, n_target = sum(target), n_other = sum(!target),
        diff_target = mean(d[target]), diff_other = mean(d[!target]),
        contrast = mean(d[target]) - mean(d[!target]),
        contrast_se = sqrt(se(d[target])^2 + se(d[!target])^2))
    both <- cbind(A, B)
    sample_rows[[a]] <- data.table(
        arm = a, sample = colnames(both),
        group = rep(c(group_A, group_B), c(ncol(A), ncol(B))),
        rate_target = colMeans(both[target, , drop = FALSE]),
        rate_other = colMeans(both[!target, , drop = FALSE]))
    summit_rows[[a]] <- data.table(arm = a, summit = summits$summit[hit[target]],
                                   d = d[target])[
        , .(n_sites = .N, diff = mean(d)), by = .(arm, summit)][n_sites >= min_sites]
}
site_dt <- rbindlist(site_rows)
sample_dt <- rbindlist(sample_rows)
sample_dt[, target_minus_other := rate_target - rate_other]
summit_dt <- rbindlist(summit_rows)

raw_summit <- summit_dt[arm == "raw", .(summit, raw_diff = diff)]
summit_summary <- summit_dt[raw_summit, on = "summit"][, .(
    summits = .N, mean_diff = mean(diff), median_diff = stats::median(diff),
    frac_positive = mean(diff > 0),
    frac_over_0.05 = mean(diff > 0.05), frac_under_minus_0.05 = mean(diff < -0.05),
    cor_with_raw = stats::cor(diff, raw_diff)), by = arm]

fwrite(site_dt, file.path(out_dir, "signal_site_summary.csv"))
fwrite(sample_dt, file.path(out_dir, "signal_sample_levels.csv"))
fwrite(summit_dt, file.path(out_dir, "signal_per_summit.csv"))
fwrite(summit_summary, file.path(out_dir, "signal_summit_summary.csv"))

op <- options(width = 160, digits = 4)
cat(sprintf("\n%s minus %s; target = within %d bp of a summit\n", group_A, group_B, window))
cat("\nMean group difference per site\n"); print(site_dt)
cat("\nPer summit (at least", min_sites, "sites)\n"); print(summit_summary)
cat("\nPer sample: mean rate at target and other sites\n"); print(sample_dt)
options(op)
