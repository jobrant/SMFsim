#!/usr/bin/env Rscript

# estimate_efficiency_sd.R
#
# How much does labeling efficiency vary between samples in real data? The
# random-efficiency scenarios (random_sd05, random_sd10) draw each sample's
# efficiency with a relative spread (CV) of about 6% and 12%; this estimates
# the same quantity from replicates.
#
# Replicates of one group share their biology, so a difference in their
# overall GpC methylation level is taken as a difference in efficiency. Each
# sample is reduced to methylated and total read counts per 1 kb bin, so
# shallow whole-genome data and deeper data are treated the same way. Within
# a group, over the bins with at least `min_cov` reads in every replicate,
# a sample's level is the mean of its bin rates, and the spread is the SD of
# log level around the group mean, pooled over groups (degrees of freedom =
# samples - groups). On the log scale that SD is the CV of efficiency under
# a multiplicative model. It is an upper bound on the technical spread where
# replicates also differ biologically (separate cultures).
#
# Only the M-series replicates are separate labeling reactions. The public
# NOMe-seq data have ONE library per cell type (stated in its paper), so the
# files A, B, C of a cell line are the same library sequenced more than once
# and cannot differ in efficiency. They are kept as a control: their spread
# (about 1%) is what this estimate gives when efficiency is identical, so the
# M-series spread is not measurement noise. The two are never pooled.
#
# The spread is also given within thirds of the bins by methylation level: a
# purely multiplicative efficiency gives the same relative spread in each.
#
# Usage, from the manuscript root:
#   Rscript SMFsim/inst/scripts/estimate_efficiency_sd.R [out_dir] [groups]
# out_dir defaults to results/efficiency_sd; the per-sample bin counts are
# cached there. groups is a comma-separated list of M-series groups to pool
# (default M1,M2, the conditions used in the manuscript), or "all".
# Further datasets can be added as a third argument: a comma-separated list
# of name=folder, where each folder holds a sample_sheet.csv (group_id,
# sample_id, file_name) and an allc/ folder, as data/m-series does. Each is
# reported on its own and never pooled with another dataset.

suppressMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[1] else "results/efficiency_sd"
m_groups <- if (length(args) >= 2) args[2] else "M1,M2"
extra <- if (length(args) >= 3) args[3] else ""
dir.create(file.path(out_dir, "bins"), recursive = TRUE, showWarnings = FALSE)

bin_bp  <- 1000L
min_cov <- 20L

# --- Samples: dataset, group, sample, file ---------------------------------
m_sheet <- fread("data/m-series/sample_sheet.csv")
m_series <- m_sheet[, .(dataset = "M-series", group = group_id,
                        sample = sub("^allc_", "", sample_id),
                        file = file.path("data/m-series/allc", file_name))]
if (m_groups != "all") {
    keep <- trimws(strsplit(m_groups, ",")[[1]])
    missing <- setdiff(keep, m_series$group)
    if (length(missing)) stop("M-series groups not in the sample sheet: ",
                              paste(missing, collapse = ", "))
    m_series <- m_series[group %in% keep]
}
if (uniqueN(m_series$group) == nrow(m_series))
    stop("Each selected M-series group has one sample; no replicates")
m_series[, dataset := sprintf("M-series (%s)",
                              paste(sort(unique(group)), collapse = ", "))]
# The NOMe-seq sample sheet names files that are not in the folder, so the
# groups are read from the file names: <cell line><replicate letter>_cov1_GCH.
p_files <- list.files("data/prec-data/allc", pattern = "_GCH\\.tsv\\.gz$",
                      full.names = TRUE)
p_sample <- sub("_cov1_GCH\\.tsv\\.gz$", "", basename(p_files))
public <- data.table(dataset = "NOMe-seq (public; one library per cell line)",
                     group = sub("[A-Z]$", "", p_sample), sample = p_sample,
                     file = p_files)
samples <- rbind(m_series, public)
for (e in trimws(strsplit(extra, ",")[[1]])) {
    parts <- regmatches(e, regexpr("=", e), invert = TRUE)[[1]]
    if (length(parts) != 2) stop("Expected name=folder, got '", e, "'")
    sheet <- fread(file.path(parts[2], "sample_sheet.csv"))
    samples <- rbind(samples, sheet[, .(
        dataset = parts[1], group = group_id,
        sample = sub("^allc_", "", sample_id),
        file = file.path(parts[2], "allc", file_name))])
}
if (anyDuplicated(samples$sample))
    stop("Sample names must be unique across datasets (they name the cache)")
stopifnot(all(file.exists(samples$file)))
print(samples[, .(samples = .N), by = .(dataset, group)])

# --- Per-sample counts in 1 kb bins (autosomes), cached --------------------
bin_counts <- function(file, sample) {
    cache <- file.path(out_dir, "bins", paste0(sample, ".tsv.gz"))
    if (file.exists(cache)) return(fread(cache))
    message("  binning ", sample)
    awk <- sprintf(paste0(
        "awk -F'\\t' '{c=$1; sub(/^chr/,\"\",c); if (c ~ /^[0-9]+$/) ",
        "{k=c\"\\t\"int($2/%d); m[k]+=$5; n[k]+=$6}} ",
        "END {for (k in n) print k\"\\t\"m[k]\"\\t\"n[k]}'"), bin_bp)
    d <- fread(cmd = paste("zcat", shQuote(file), "|", awk), header = FALSE,
               col.names = c("chr", "bin", "mc", "cov"))
    fwrite(d, cache, sep = "\t")
    d
}

# --- Per group: sample levels over the bins all replicates cover -----------
group_levels <- function(g) {
    counts <- lapply(seq_len(nrow(g)), function(i) {
        d <- bin_counts(g$file[i], g$sample[i])[cov >= min_cov]
        d[, .(chr, bin, rate = mc / cov, cov)]
    })
    common <- Reduce(function(a, b) merge(a, b, by = c("chr", "bin")),
                     lapply(counts, function(d) d[, .(chr, bin)]))
    rates <- sapply(counts, function(d) d[common, on = c("chr", "bin"), rate])
    covs  <- sapply(counts, function(d) d[common, on = c("chr", "bin"), cov])
    colnames(rates) <- g$sample
    # Thirds of the common bins by their mean rate across the replicates.
    third <- cut(rank(rowMeans(rates), ties.method = "first"),
                 breaks = 3, labels = c("low", "middle", "high"))
    one <- function(idx, stratum) data.table(
        dataset = g$dataset[1], group = g$group[1], sample = g$sample,
        stratum = stratum, n_bins = sum(idx),
        median_bin_cov = apply(covs[idx, , drop = FALSE], 2, stats::median),
        level = colMeans(rates[idx, , drop = FALSE]))
    rbind(one(rep(TRUE, nrow(rates)), "all"),
          rbindlist(lapply(levels(third), function(s) one(third == s, s))))
}

levels_dt <- rbindlist(lapply(split(samples, by = c("dataset", "group")),
                              group_levels))
levels_dt[, rel := level / exp(mean(log(level))), by = .(dataset, group, stratum)]
levels_dt[, dev := log(rel)]
fwrite(levels_dt, file.path(out_dir, "sample_levels.csv"))

# --- Pooled within-group spread ---------------------------------------------
pooled <- function(d) {
    df <- nrow(d) - uniqueN(d$group)
    s <- sqrt(sum(d$dev^2) / df)
    data.table(groups = uniqueN(d$group), samples = nrow(d), df = df, cv = s,
               cv_lo = s * sqrt(df / stats::qchisq(0.975, df)),
               cv_hi = s * sqrt(df / stats::qchisq(0.025, df)),
               max_fold = max(d[, max(rel) / min(rel), by = group]$V1))
}
spread <- levels_dt[, pooled(.SD), by = .(dataset, stratum)]
num <- c("cv", "cv_lo", "cv_hi", "max_fold")
spread[, (num) := lapply(.SD, signif, 3), .SDcols = num]
fwrite(spread, file.path(out_dir, "efficiency_spread.csv"))

op <- options(width = 160)
cat("\nSample levels (all bins), relative to the group mean\n")
print(levels_dt[stratum == "all", .(dataset, group, sample, n_bins, median_bin_cov,
                                    level = round(level, 4), rel = round(rel, 3))])
cat("\nPooled within-group spread (CV, 95% interval). Efficiency spread for the\n",
    "M-series; for the public NOMe-seq data, the noise floor of the estimate.\n", sep = "")
print(spread[order(stratum != "all", dataset)])
cat("\nFor comparison: random_sd05 has CV about 0.06, random_sd10 about 0.12,\n",
    "random_sd15 about 0.17.\n", sep = "")
options(op)
