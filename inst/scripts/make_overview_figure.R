#!/usr/bin/env Rscript

# make_overview_figure.R
#
# The method-overview figure: what SMFnorm does, shown on real data.
#
# The four replicates of one condition (default M1) are split into two halves
# that differ in overall methylation level (N2+N4 against N3+N5, the split
# with the largest gap in validate_real_null.R). The halves are the same
# biology, so the gap between them is technical. Sites are binned by their
# mean rate across the four samples in the raw data, and for each sample and
# bin the figure shows the sample's mean rate minus the mean of the four
# samples, at three stages:
#   raw data; after the within-group step; after the within- and
#   between-group steps.
# Above them, a diagram of the steps.
#
# Usage, from the manuscript root (about 10 minutes and 10 GB genome-wide):
#   Rscript SMFsim/inst/scripts/make_overview_figure.R [out_dir]
#
# out_dir defaults to results/figures/manuscript. The per-bin table is
# written to table_overview_curves.csv there; when it exists the figure is
# redrawn from it without loading the data (OVERVIEW_RECOMPUTE=1 forces a
# recomputation).
#
# Environment variables (optional):
#   OVERVIEW_GROUP   group to split                  (default M1)
#   OVERVIEW_LOW     the two replicates of one half  (default M1N2,M1N4)
#   OVERVIEW_CHR     chromosome regex                (default: all standard)
#   OVERVIEW_BINS    number of rate bins shown       (default 20)

suppressMessages({
    library(data.table)
    library(ggplot2)
})
if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop("This script needs the patchwork package.", call. = FALSE)
}
library(patchwork)

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[1] else "results/figures/manuscript"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
curve_file <- file.path(out_dir, "table_overview_curves.csv")

group  <- Sys.getenv("OVERVIEW_GROUP", "M1")
low    <- trimws(strsplit(Sys.getenv("OVERVIEW_LOW", "M1N2,M1N4"), ",")[[1]])
chr    <- Sys.getenv("OVERVIEW_CHR", "")
n_bins <- as.integer(Sys.getenv("OVERVIEW_BINS", "20"))

stage_labels <- c(raw = "Raw", within = "After the within-group step",
                  both = "After the within- and between-group steps")


# Per-bin curves --------------------------------------------------------------

compute_curves <- function() {
    if (requireNamespace("devtools", quietly = TRUE) && file.exists("SMFsim/DESCRIPTION")) {
        suppressMessages(devtools::load_all("SMFsim/", quiet = TRUE))
    } else {
        library(SMFsim)
    }
    cfg <- parse_args(character(0))
    cfg$wt_group_id <- group
    if (nzchar(chr)) cfg$chr_pattern <- chr
    reps <- prepare_wt_replicates(cfg)
    nm <- sub("^allc_", "", names(reps))
    if (!all(low %in% nm)) {
        stop("OVERVIEW_LOW names replicates not in group ", group, ": ",
             paste(setdiff(low, nm), collapse = ", "), call. = FALSE)
    }
    ia <- which(nm %in% low)
    ib <- setdiff(seq_along(nm), ia)
    pg <- list(PseudoA = setNames(lapply(reps[ia], copy), paste0("PseudoA_", names(reps)[ia])),
               PseudoB = setNames(lapply(reps[ib], copy), paste0("PseudoB_", names(reps)[ib])),
               params = list())

    rates_of <- function(dat) {
        r <- do.call(cbind, lapply(unlist(dat, recursive = FALSE), `[[`, "rate"))
        colnames(r) <- c(nm[ia], nm[ib])
        r
    }
    mc <- cfg$min_coverage %||% 10
    stages <- list(
        raw    = rates_of(run_raw(pg)$data),
        within = rates_of(run_SMFnorm(pg, min_coverage = mc,
                                      rate_between_groups = FALSE)$data),
        both   = rates_of(run_SMFnorm(pg, min_coverage = mc,
                                      rate_between_groups = TRUE)$data))
    stopifnot(length(unique(vapply(stages, nrow, integer(1)))) == 1)

    # One set of bins for all stages: equal numbers of sites by raw mean rate.
    m <- rowMeans(stages$raw)
    bin <- cut(rank(m, ties.method = "first"), breaks = n_bins, labels = FALSE)
    bin_rate <- tapply(m, bin, mean)
    rbindlist(lapply(names(stages), function(st) {
        r <- stages[[st]]
        bm <- apply(r, 2, function(x) tapply(x, bin, mean))
        data.table(stage = st, bin = rep(seq_len(n_bins), ncol(r)),
                   bin_rate = rep(as.numeric(bin_rate), ncol(r)),
                   sample = rep(colnames(r), each = n_bins),
                   half = rep(ifelse(colnames(r) %in% low, "low", "high"), each = n_bins),
                   sample_rate = as.numeric(bm),
                   deviation = as.numeric(bm - rowMeans(bm)),
                   n_sites = nrow(r))
    }))
}

if (file.exists(curve_file) && !identical(Sys.getenv("OVERVIEW_RECOMPUTE"), "1")) {
    curves <- fread(curve_file)
    message("Read ", curve_file)
} else {
    curves <- compute_curves()
    fwrite(curves, curve_file)
    message("Wrote ", curve_file)
}


# Figure ----------------------------------------------------------------------

ink <- "#191919"; ink2 <- "#666666"; grid_col <- "#e6e6e6"
theme_ms <- function(base_size = 9) {
    theme_minimal(base_size = base_size) +
        theme(text = element_text(colour = ink),
              axis.text = element_text(colour = ink2),
              panel.grid.minor = element_blank(),
              panel.grid.major.x = element_blank(),
              panel.grid.major.y = element_line(colour = grid_col, linewidth = 0.3),
              axis.line.x = element_line(colour = ink2, linewidth = 0.3),
              axis.ticks.x = element_line(colour = ink2, linewidth = 0.3),
              strip.text = element_text(colour = ink, face = "bold", hjust = 0),
              legend.position = "bottom", legend.title = element_blank(),
              plot.background = element_rect(fill = "white", colour = NA))
}

# The two halves get one colour each; replicates within a half differ by shape.
half_of <- unique(curves[, .(sample, half)])
setorder(half_of, -half, sample)          # low half first
half_cols <- c(low = "#257de0", high = "#f47230")
sample_cols <- setNames(half_cols[half_of$half], half_of$sample)
sample_shapes <- setNames(c(16, 17, 16, 17)[seq_len(nrow(half_of))], half_of$sample)
half_name <- function(h) paste0("half ", if (h == "low") "1" else "2")
sample_labs <- setNames(sprintf("%s (%s)", sub(paste0("^", group), "", half_of$sample),
                                vapply(half_of$half, half_name, character(1))),
                        half_of$sample)

curves[, st := factor(stage_labels[stage], levels = stage_labels)]
curves[, sample := factor(sample, levels = half_of$sample)]
p_curves <- ggplot(curves, aes(bin_rate, deviation, colour = sample, shape = sample,
                               group = sample)) +
    geom_hline(yintercept = 0, colour = ink2, linewidth = 0.3) +
    geom_line(linewidth = 0.5) +
    geom_point(size = 1.5) +
    facet_grid(. ~ st, labeller = label_wrap_gen(28)) +
    scale_colour_manual(values = sample_cols, labels = sample_labs) +
    scale_shape_manual(values = sample_shapes, labels = sample_labs) +
    labs(x = "Mean methylation rate of the sites in a bin (raw data)",
         y = "Sample rate minus\nmean of the samples") +
    theme_ms() + theme(panel.spacing = unit(14, "pt"))

# Diagram of the steps.
boxes <- data.table(
    x = c(1, 2, 3, 4),
    head = c("Shared sites", "Rate bins", "Within groups", "Between groups"),
    body = c("Sites present in\nevery sample",
             "Sites grouped by mean\nrate, equal numbers\nper bin",
             "In each bin, every\nreplicate is shifted to\nthe mean of its group",
             "In each bin, every\nsample is shifted to the\nmean of all samples"),
    note = c("", "", "", "optional"))
bw <- 0.42
p_diagram <- ggplot(boxes) +
    geom_rect(aes(xmin = x - bw, xmax = x + bw, ymin = 0.05, ymax = 1),
              fill = "#f4f6f9", colour = ink2, linewidth = 0.3,
              linetype = ifelse(boxes$note == "optional", "dashed", "solid")) +
    geom_text(aes(x, 0.86, label = head), fontface = "bold", size = 3, colour = ink) +
    geom_text(aes(x, 0.46, label = body), size = 2.6, colour = ink, lineheight = 0.95) +
    geom_text(aes(x, 0.12, label = note), size = 2.4, colour = ink2, fontface = "italic") +
    geom_segment(data = data.table(x = 1:3),
                 aes(x = x + bw + 0.02, xend = x + 1 - bw - 0.02, y = 0.52, yend = 0.52),
                 arrow = arrow(length = unit(4, "pt"), type = "closed"),
                 colour = ink2, linewidth = 0.3) +
    annotate("text", x = 2.5, y = -0.12, size = 2.8, colour = ink, parse = TRUE,
             label = "paste(\"rate of sample \", italic(s), \" at a site in bin \", italic(b), \":   \", italic(x) * minute == italic(M)[italic(b)] + alpha * (italic(x) - italic(m)[italic(sb)]))") +
    coord_cartesian(xlim = c(0.5, 4.5), ylim = c(-0.22, 1.02), expand = FALSE) +
    theme_void() + theme(plot.background = element_rect(fill = "white", colour = NA))

p <- p_diagram / p_curves + plot_layout(heights = c(0.62, 1)) +
    plot_annotation(tag_levels = "A") &
    theme(plot.tag = element_text(face = "bold", size = 11))
for (ext in c("png", "pdf")) {
    ggsave(file.path(out_dir, paste0("fig_main_overview.", ext)), p,
           width = 7.2, height = 5, dpi = 300, bg = "white")
}
message("Wrote fig_main_overview (.png, .pdf)")
