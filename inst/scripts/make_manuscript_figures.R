#!/usr/bin/env Rscript

# make_manuscript_figures.R
#
# Manuscript figures and tables from the across-seed benchmark results.
#
# Reads the per-seed tables that summarize_seeds.R and
# diagnose_spikein_calls.R write under
#   <base>/<model>/all_seeds/<block>/
# for the blocks control_within, control_within_only, bias_parametric,
# broad_between and broad_within, and writes to <out_dir>, per efficiency
# model:
#
#   fig_null_false_positives_<model>     false-positive calls in the null runs
#   fig_spikein_sensitivity_<model>      sensitivity vs effect size, bias scenarios
#   fig_spikein_sensitivity_within_<model>  the same, within-group scenarios
#   fig_broad_tradeoff_<model>           raw vs within-only vs within + between
#
# each as .png (300 dpi) and .pdf, and one table per figure with both models
# (mean, sd, min and max across seeds):
#
#   table_null_false_positives.csv
#   table_spikein_sensitivity.csv
#   table_broad_tradeoff.csv
#
# In the within-group scenarios SMFnorm is the within-group step alone
# (block control_within_only); in the between-group bias scenarios it is
# within + between. If control_within_only has not been run, SMFnorm in the
# within-group scenarios falls back to control_within (within + between) and
# the figures say so.
#
# Every figure shows each seed as a small point and the mean across seeds as
# a large one (or a line); with five seeds that is more honest than an error
# bar.
#
# Usage, from the manuscript root:
#   Rscript SMFsim/inst/scripts/make_manuscript_figures.R [base_dir] [out_dir]
#
# base_dir defaults to results/bias_experiment, out_dir to
# results/figures/manuscript.
#
# When their results exist it also writes
#   fig_bias_settings_<model>      raw vs SMFnorm within-only vs within +
#                                  between in the bias scenarios (block
#                                  bias_within_only), table_bias_settings.csv
#   fig_random_efficiency_<model>  the random-efficiency scenarios against
#                                  the chance gap between the group means
#                                  (<dirname(base_dir)>/random_efficiency/, or
#                                  SMFSIM_RANDOM), table_random_efficiency.csv
#
#   fig_real_null                  the real-data null: every 2-vs-2 split of
#                                  the M1 replicates (validate_real_null.R,
#                                  <dirname(base_dir)>/real_null_M1/ or
#                                  SMFSIM_REAL_NULL), table_real_null.csv
#
# The main-text figures combine these, without titles and with panel letters:
#   fig_main_benchmark_<model>       null false positives; sensitivity (called)
#   fig_main_efficiency_gap_<model>  random efficiencies; the real-data null
#   fig_main_broad_tradeoff_<model>  the broad-difference trade-off
#
#   fig_sensitivity_direction_<model>  raw and SMFnorm sensitivity under bias,
#                                  split by whether the planted difference
#                                  is in the direction of the bias or against
#                                  it (needs diagnose_spikein_calls.R),
#                                  table_sensitivity_direction.csv
#
# The supplementary figures are the remaining ones without titles, numbered in
# the order the text cites them (fig_supp_S<n>_<name>, listed in
# supplementary_figures.csv).
#
# When the alpha sweep has been run (jobs/alpha_sweep, results under
# <dirname(base_dir)>/alpha_sweep/<model>/<within|between>_<alpha>/seed_<n>/,
# or the directory in SMFSIM_ALPHA_SWEEP), it also writes
#   fig_alpha_sweep_within_<model>, fig_alpha_sweep_between_<model>
#   table_alpha_sweep.csv

suppressMessages({
    library(data.table)
    library(ggplot2)
})
if (!requireNamespace("patchwork", quietly = TRUE)) {
    stop("This script needs the patchwork package.", call. = FALSE)
}
library(patchwork)

args <- commandArgs(trailingOnly = TRUE)
base    <- if (length(args) >= 1) args[1] else "results/bias_experiment"
out_dir <- if (length(args) >= 2) args[2] else "results/figures/manuscript"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

models <- c("multiplicative", "logit")
models <- models[dir.exists(file.path(base, models, "all_seeds"))]
if (!length(models)) stop("No <model>/all_seeds under ", base, call. = FALSE)


# Labels, colours, theme ----------------------------------------------------

method_labels <- c(raw = "Raw", downsampled = "Downsampled", SMFnorm = "SMFnorm",
                   ComBatMet_balanced = "ComBat-met (balanced)",
                   ComBatMet_median = "ComBat-met (median)")
# Fixed colour and shape per method, the same in every figure.
method_colors <- setNames(c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"),
                          method_labels)
method_shapes <- setNames(c(16, 17, 15, 18, 4), method_labels)

arm_labels <- c(raw = "Raw", within = "SMFnorm, within-group only",
                both = "SMFnorm, within + between")
arm_colors <- setNames(c("#257de0", "#00b894", "#6a4ce2"), arm_labels)
arm_shapes <- setNames(c(16, 15, 17), arm_labels)

scenario_labels <- c(
    mild = "Mild", moderate = "Moderate", severe = "Severe",
    aligned_moderate = "Aligned,\nmoderate", aligned_strong = "Aligned,\nstrong",
    imbalanced_moderate = "Imbalanced,\nmoderate",
    imbalanced_strong = "Imbalanced,\nstrong",
    broad_10 = "10%", broad_30 = "30%", broad_50 = "50%",
    broad_30_aligned = "30%, with\nefficiency bias")

.lab <- function(x, labels) factor(labels[as.character(x)], levels = labels)

ink <- "#191919"; ink2 <- "#666666"; grid_col <- "#e6e6e6"
theme_ms <- function(base_size = 9) {
    theme_minimal(base_size = base_size) +
        theme(text = element_text(colour = ink),
              axis.text = element_text(colour = ink2),
              axis.title = element_text(colour = ink),
              panel.grid.minor = element_blank(),
              panel.grid.major.x = element_blank(),
              panel.grid.major.y = element_line(colour = grid_col, linewidth = 0.3),
              axis.line.x = element_line(colour = ink2, linewidth = 0.3),
              axis.ticks.x = element_line(colour = ink2, linewidth = 0.3),
              strip.text = element_text(colour = ink, face = "bold", hjust = 0),
              plot.title = element_text(face = "bold", size = rel(1.05)),
              plot.title.position = "plot",
              plot.subtitle = element_text(colour = ink2),
              legend.position = "bottom", legend.title = element_blank(),
              legend.key.height = unit(10, "pt"),
              plot.background = element_rect(fill = "white", colour = NA))
}

# Every figure is also kept in `built`, for the composed main-text figures.
built <- new.env()
.save <- function(p, name, width, height, write = TRUE) {
    assign(name, p, envir = built)
    if (!write) return(invisible())
    for (ext in c("png", "pdf")) {
        ggsave(file.path(out_dir, paste0(name, ".", ext)), p, width = width,
               height = height, dpi = 300, bg = "white")
    }
    message("  wrote ", name, " (.png, .pdf)")
}

.read <- function(model, block, file) {
    f <- file.path(base, model, "all_seeds", block, file)
    if (!file.exists(f)) return(NULL)
    fread(f)
}

.across <- function(dt, value, by) {
    dt[, .(n_seeds = .N, mean = mean(.v), sd = stats::sd(.v),
           min = min(.v), max = max(.v)), by = by, env = list(.v = value)]
}


# 1. Null false positives ---------------------------------------------------

null_block_labels <- c(
    control_within  = "Efficiency differs within groups",
    bias_parametric = "Efficiency differs between groups")

# Whether the within-only control block is there for this model.
.has_within_only <- function(model) {
    file.exists(file.path(base, model, "all_seeds", "control_within_only",
                          "null_by_seed.csv"))
}
.within_note <- function(model) {
    if (.has_within_only(model)) "within-group step only" else
        "within + between (control_within_only not run)"
}

.null_data <- function(model) {
    d <- rbindlist(lapply(names(null_block_labels), function(b) {
        d <- .read(model, b, "null_by_seed.csv")
        if (is.null(d)) return(NULL)
        d[, .(model = model, block = b, seed, scenario, method, FP)]
    }))
    # SMFnorm in the within-group scenarios: the within-only run.
    if (.has_within_only(model)) {
        w <- .read(model, "control_within_only", "null_by_seed.csv")
        d <- rbind(d[!(block == "control_within" & method == "SMFnorm")],
                   w[method == "SMFnorm", .(model = model, block = "control_within",
                                            seed, scenario, method, FP)])
    }
    d
}

plot_null <- function(model) {
    d <- .null_data(model)
    if (!nrow(d)) return(NULL)
    d[, `:=`(m = .lab(method, method_labels), s = .lab(scenario, scenario_labels),
             panel = .lab(block, null_block_labels))]
    mean_d <- d[, .(FP = mean(FP)), by = .(panel, s, m)]
    dodge <- position_dodge(width = 0.7)
    p <- ggplot(d, aes(s, FP, colour = m, shape = m, group = m)) +
        geom_point(position = dodge, size = 0.9, alpha = 0.45) +
        geom_point(data = mean_d, position = dodge, size = 2.6) +
        facet_grid(. ~ panel, scales = "free_x", space = "free_x") +
        scale_y_continuous(trans = scales::pseudo_log_trans(base = 10, sigma = 1),
                           breaks = c(0, 10, 100, 1000, 10000),
                           labels = scales::comma) +
        scale_colour_manual(values = method_colors, drop = FALSE) +
        scale_shape_manual(values = method_shapes, drop = FALSE) +
        labs(x = NULL, y = "False-positive calls (log scale)",
             title = "False-positive calls when the groups do not differ",
             subtitle = paste0("Null simulation, ", model, " efficiency model. ",
                               "Large symbols: mean of ", uniqueN(d$seed),
                               " seeds; small: each seed.\nSMFnorm: ",
                               .within_note(model), " (left), within + between ",
                               "(right).")) +
        theme_ms()
    .save(p, paste0("fig_null_false_positives_", model), 7.2, 4)
    .across(d, "FP", c("model", "block", "scenario", "method"))
}


# 2. Spike-in sensitivity ---------------------------------------------------

measure_labels <- c(
    called      = "Called: q < 0.05 and |difference| >= 0.1",
    significant = "Significant: q < 0.05")

# Per seed: the share of planted regions called, and the share significant
# (called, or significant with an effect under the 0.1 cut).
.sens_data <- function(model, block) {
    d <- .sens_block(model, block)
    if (block == "control_within" && !is.null(d) && .has_within_only(model)) {
        w <- .sens_block(model, "control_within_only")
        if (!is.null(w)) {
            d <- rbind(d[method != "SMFnorm"],
                       w[method == "SMFnorm"][, block := "control_within"])
        }
    }
    d
}

.sens_block <- function(model, block) {
    st <- .read(model, block, "spikein_region_status_by_seed.csv")
    if (!is.null(st)) {
        d <- st[, .(called = mean(status == "called"),
                    significant = mean(status %in% c("called", "sig_below_cut"))),
                by = .(seed, scenario, effect_size, method)]
    } else {
        d <- .read(model, block, "spikein_by_seed.csv")
        if (is.null(d)) return(NULL)
        if (!"sensitivity_significant" %in% names(d)) d[, sensitivity_significant := NA_real_]
        d <- d[, .(seed, scenario = efficiency_scenario, effect_size, method,
                   called = sensitivity, significant = sensitivity_significant)]
    }
    d <- melt(d, measure.vars = c("called", "significant"),
              variable.name = "measure", value.name = "sensitivity")
    d[, `:=`(model = model, block = block)]
    d[]
}

plot_sensitivity <- function(model, block, name, title, note = NULL,
                             measures = names(measure_labels), write = TRUE) {
    d <- .sens_data(model, block)
    if (is.null(d) || !nrow(d)) return(NULL)
    d <- d[!is.na(sensitivity) & measure %in% measures]
    d[, `:=`(m = .lab(method, method_labels),
             s = .lab(scenario, gsub("\n", " ", scenario_labels)),
             meas = .lab(measure, measure_labels))]
    mean_d <- d[, .(sensitivity = mean(sensitivity)), by = .(meas, s, m, effect_size)]
    p <- ggplot(d, aes(effect_size, sensitivity, colour = m, shape = m, group = m)) +
        geom_point(size = 0.7, alpha = 0.35) +
        geom_line(data = mean_d, linewidth = 0.6) +
        geom_point(data = mean_d, size = 1.9) +
        facet_grid(meas ~ s, labeller = labeller(meas = label_wrap_gen(24))) +
        scale_x_continuous(breaks = sort(unique(d$effect_size)),
                           labels = function(x) format(x, drop0trailing = TRUE),
                           expand = expansion(mult = 0.08)) +
        scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
        scale_colour_manual(values = method_colors, drop = FALSE) +
        scale_shape_manual(values = method_shapes, drop = FALSE) +
        labs(x = "Planted difference in methylation rate",
             y = "Share of planted regions detected", title = title,
             subtitle = paste0("Spike-in simulation, ", model, " efficiency model. ",
                               "Lines: mean of ", uniqueN(d$seed),
                               " seeds; small symbols: each seed.",
                               if (!is.null(note)) paste0("\nSMFnorm: ", note, "."))) +
        theme_ms() +
        theme(strip.text.y = element_text(face = "plain", angle = 270, hjust = 0.5),
              panel.spacing = unit(12, "pt"))
    if (length(measures) == 1) p <- p + facet_grid(. ~ s)
    .save(p, name, 7.2, 4.6, write = write)
    .across(d, "sensitivity", c("model", "block", "scenario", "effect_size",
                                "method", "measure"))
}


# 2b. Sensitivity by direction of the planted difference ---------------------

# In every between-group bias scenario group A is labeled more efficiently,
# so the bias raises A relative to B everywhere. A planted difference with A
# higher (planted_sign +1) is in the direction of the bias; one with B higher
# is against it. Raw data detect the first kind and miss the second.
direction_labels <- c(`1` = "In the direction of the bias",
                      `-1` = "Against the bias")

plot_direction <- function(model, methods = c("raw", "SMFnorm")) {
    st <- .read(model, "bias_parametric", "spikein_region_status_by_seed.csv")
    if (is.null(st) || !"planted_sign" %in% names(st)) return(NULL)
    d <- st[method %in% methods & !is.na(planted_sign),
            .(called = mean(status == "called"),
              significant = mean(status %in% c("called", "sig_below_cut")),
              n_regions = .N),
            by = .(seed, scenario, effect_size, method, planted_sign)]
    d[, `:=`(m = .lab(method, method_labels),
             s = .lab(scenario, gsub("\n", " ", scenario_labels)),
             dir = .lab(planted_sign, direction_labels))]
    mean_d <- d[, .(called = mean(called)), by = .(s, m, dir, effect_size)]
    p <- ggplot(d, aes(effect_size, called, colour = m, shape = m,
                       group = interaction(m, dir))) +
        geom_point(size = 0.7, alpha = 0.35) +
        geom_line(data = mean_d, aes(linetype = dir), linewidth = 0.6) +
        geom_point(data = mean_d, size = 1.9) +
        facet_grid(. ~ s) +
        scale_x_continuous(breaks = sort(unique(d$effect_size)),
                           labels = function(x) format(x, drop0trailing = TRUE),
                           expand = expansion(mult = 0.08)) +
        scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
        scale_colour_manual(values = method_colors[levels(droplevels(d$m))]) +
        scale_shape_manual(values = method_shapes[levels(droplevels(d$m))]) +
        scale_linetype_manual(values = setNames(c("solid", "dashed"),
                                                direction_labels)) +
        labs(x = "Planted difference in methylation rate",
             y = "Share of planted regions called",
             title = "Raw data detect differences only in the direction of the bias",
             subtitle = paste0(tools::toTitleCase(model), " efficiency model. ",
                               "Lines: mean of ", uniqueN(d$seed),
                               " seeds; small symbols: each seed.")) +
        theme_ms() +
        theme(panel.spacing = unit(12, "pt"), legend.box = "vertical",
              legend.key.width = unit(22, "pt"), legend.margin = margin(0, 0, 0, 0))
    .save(p, paste0("fig_sensitivity_direction_", model), 7.2, 3.9)
    out <- melt(d[, .(model = model, seed, scenario, effect_size, method,
                      planted_sign, called, significant)],
                measure.vars = c("called", "significant"),
                variable.name = "measure", value.name = "sensitivity")
    .across(out, "sensitivity", c("model", "scenario", "effect_size", "method",
                                  "planted_sign", "measure"))
}


# 3. Broad-difference trade-off ---------------------------------------------

.broad_arms <- function(model, file) {
    b <- .read(model, "broad_between", file)
    w <- .read(model, "broad_within", file)
    if (is.null(b) || is.null(w)) return(NULL)
    rbind(b[method == "raw"][, arm := "raw"],
          w[method == "SMFnorm"][, arm := "within"],
          b[method == "SMFnorm"][, arm := "both"], fill = TRUE)
}

plot_broad <- function(model, effect = 0.15) {
    n <- .broad_arms(model, "null_by_seed.csv")
    s <- .broad_arms(model, "spikein_by_seed.csv")
    if (is.null(n) || is.null(s)) return(NULL)
    s <- s[abs(effect_size - effect) < 1e-8]
    d <- rbind(
        n[, .(seed, scenario, arm, measure = "retained", value = domain_retained)],
        n[, .(seed, scenario, arm, measure = "off_domain", value = as.numeric(FP))],
        s[, .(seed, scenario = efficiency_scenario, arm, measure = "sensitivity",
              value = sensitivity)])
    d[, `:=`(a = .lab(arm, arm_labels), s = .lab(scenario, scenario_labels))]
    mean_d <- d[, .(value = mean(value)), by = .(measure, s, a)]
    dodge <- position_dodge(width = 0.55)

    panel <- function(meas, ylab, title, log = FALSE) {
        p <- ggplot(d[measure == meas], aes(s, value, colour = a, shape = a, group = a)) +
            geom_point(position = dodge, size = 0.9, alpha = 0.45) +
            geom_point(data = mean_d[measure == meas], position = dodge, size = 2.6) +
            scale_colour_manual(values = arm_colors, drop = FALSE) +
            scale_shape_manual(values = arm_shapes, drop = FALSE) +
            labs(x = "Share of genome that truly differs", y = ylab, title = title) +
            theme_ms() + theme(plot.title = element_text(size = rel(0.95)))
        if (log) {
            p + scale_y_log10(labels = scales::comma)
        } else {
            p + scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25))
        }
    }
    p <- panel("retained", "Share of domain windows with a call",
               "Real broad difference kept") +
        panel("off_domain", "Calls outside the domains (log scale)",
              "False calls elsewhere", log = TRUE) +
        panel("sensitivity", "Share of planted regions called",
              sprintf("Focal regions found (difference %.2f)", effect)) +
        plot_layout(guides = "collect") +
        plot_annotation(
            title = "The between-group step removes real broad differences",
            subtitle = paste0("Group B raised by 0.15 over 1 Mb domains, ", model,
                              " efficiency model. Large symbols: mean of ",
                              uniqueN(d$seed), " seeds; small: each seed."),
            theme = theme_ms()) &
        theme(legend.position = "bottom")
    .save(p, paste0("fig_broad_tradeoff_", model), 9.5, 4)
    d[, model := model]
    .across(d, "value", c("model", "scenario", "arm", "measure"))
}


# 4. Alpha sweep (supplement) -----------------------------------------------

alpha_dir <- Sys.getenv("SMFSIM_ALPHA_SWEEP", file.path(dirname(base), "alpha_sweep"))
alpha_effect <- 0.15

# Every seed of every alpha value of one sweep: null false positives, spike-in
# sensitivity at `alpha_effect`, and (broad scenarios) the domain signal kept.
.alpha_data <- function(model, sweep) {
    dirs <- Sys.glob(file.path(alpha_dir, model, paste0(sweep, "_*"), "seed_*"))
    out <- list()
    for (d in dirs) {
        alpha <- as.numeric(sub(paste0("^", sweep, "_"), "", basename(dirname(d))))
        seed  <- as.integer(sub("^seed_", "", basename(d)))
        nfs <- Sys.glob(file.path(d, "*", "null_simulation_results.csv"))
        # The within-only run of the within-group scenarios replaces the
        # earlier one made with the between-group step on.
        if ("control_within_only" %in% basename(dirname(nfs))) {
            nfs <- nfs[basename(dirname(nfs)) != "control_within"]
        }
        for (nf in nfs) {
            n <- fread(nf)[method == "SMFnorm"]
            out[[length(out) + 1]] <- n[, .(alpha, seed, scenario, measure = "fp",
                                            value = as.numeric(FP))]
            if ("domain_retained" %in% names(n) && any(!is.na(n$domain_retained))) {
                out[[length(out) + 1]] <- n[!is.na(domain_retained),
                    .(alpha, seed, scenario, measure = "retained",
                      value = domain_retained)]
            }
            sf <- file.path(dirname(nf), "spikein_simulation_results.csv")
            if (file.exists(sf)) {
                sp <- fread(sf)[method == "SMFnorm" &
                                abs(effect_size - alpha_effect) < 1e-8]
                out[[length(out) + 1]] <- sp[, .(alpha, seed,
                    scenario = efficiency_scenario, measure = "sensitivity",
                    value = sensitivity)]
            }
        }
    }
    rbindlist(out)
}

# Raw data in the same scenarios, from the main benchmark (mean across seeds).
.alpha_raw <- function(model, scenarios) {
    out <- list()
    for (b in c("control_within", "bias_parametric", "broad_between")) {
        n <- .read(model, b, "null_by_seed.csv")
        sp <- .read(model, b, "spikein_by_seed.csv")
        if (is.null(n) || is.null(sp)) next
        n <- n[method == "raw"]
        sp <- sp[method == "raw" & abs(effect_size - alpha_effect) < 1e-8]
        out[[length(out) + 1]] <- rbind(
            n[, .(scenario, measure = "fp", value = as.numeric(FP))],
            n[!is.na(domain_retained), .(scenario, measure = "retained",
                                         value = domain_retained)],
            sp[, .(scenario = efficiency_scenario, measure = "sensitivity",
                   value = sensitivity)])
    }
    r <- rbindlist(out)[scenario %in% scenarios]
    r[, .(value = mean(value)), by = .(scenario, measure)]
}

plot_alpha <- function(model, sweep) {
    d <- .alpha_data(model, sweep)
    if (!nrow(d)) return(NULL)
    one_line <- gsub("\n", " ", scenario_labels)
    one_line[grepl("^broad_", names(one_line))] <- paste(
        "Real broad difference,", one_line[grepl("^broad_", names(one_line))])
    raw <- .alpha_raw(model, unique(d$scenario))
    d[, s := .lab(scenario, one_line)]
    raw[, s := .lab(scenario, one_line)]
    mean_d <- d[, .(value = mean(value)), by = .(measure, s, alpha)]
    series <- c("SMFnorm", "Raw (no normalization)")
    cols <- setNames(c(method_colors[["SMFnorm"]], method_colors[["Raw"]]), series)

    alphas <- sort(unique(d$alpha))
    row <- function(meas, ylab, log = FALSE, last = FALSE, strips = TRUE) {
        dd <- d[measure == meas]
        p <- ggplot(dd, aes(alpha, value)) +
            geom_hline(data = raw[measure == meas & s %in% dd$s],
                       aes(yintercept = value, colour = series[2]),
                       linetype = "dashed", linewidth = 0.5) +
            geom_point(aes(colour = series[1]), size = 0.8, alpha = 0.4) +
            geom_line(data = mean_d[measure == meas],
                      aes(colour = series[1]), linewidth = 0.6) +
            geom_point(data = mean_d[measure == meas],
                       aes(colour = series[1]), size = 1.9) +
            facet_grid(. ~ s, labeller = label_wrap_gen(20)) +
            scale_x_continuous(breaks = alphas,
                               labels = function(x) ifelse(
                                   abs(x - 0.9) < 1e-8, "",
                                   format(x, drop0trailing = TRUE)),
                               expand = expansion(mult = 0.08)) +
            scale_colour_manual(values = cols, breaks = series) +
            labs(x = if (last) paste0(sweep, "_alpha") else NULL, y = ylab) +
            theme_ms() + theme(panel.spacing = unit(12, "pt"))
        if (!last) p <- p + theme(axis.text.x = element_blank())
        if (!strips) p <- p + theme(strip.text = element_blank())
        if (log) {
            p + scale_y_continuous(
                trans = scales::pseudo_log_trans(base = 10, sigma = 1),
                breaks = c(0, 10, 100, 1000, 10000), labels = scales::comma)
        } else {
            p + scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25))
        }
    }
    has_ret <- any(d$measure == "retained")
    p <- row("fp", "False-positive calls\n(null, log scale)", log = TRUE) /
        row("sensitivity", sprintf("Planted regions called\n(difference %.2f)",
                                   alpha_effect), last = TRUE, strips = FALSE)
    if (has_ret) {
        # Under the broad-difference columns, which come last.
        n_ret <- uniqueN(d[measure == "retained", scenario])
        n_other <- uniqueN(d$scenario) - n_ret
        p <- p / (plot_spacer() +
                  row("retained", "Broad difference\nkept", last = TRUE,
                      strips = FALSE) +
                  plot_layout(widths = c(max(n_other, 0.01), n_ret)))
    }
    p <- p + plot_layout(guides = "collect") +
        plot_annotation(
            title = sprintf("SMFnorm across %s_alpha", sweep),
            subtitle = paste0(
                if (sweep == "within") paste0(
                    "Efficiency differs within groups; ",
                    if (length(Sys.glob(file.path(alpha_dir, model, "within_*",
                                                  "seed_*", "control_within_only"))))
                        "between-group step off. " else "between_alpha = 1. ")
                else "Efficiency differs between groups; within_alpha = 1. ",
                tools::toTitleCase(model), " model. Line: mean of ",
                uniqueN(d$seed), " seeds; small symbols: each seed."),
            theme = theme_ms()) &
        theme(legend.position = "bottom")
    .save(p, sprintf("fig_alpha_sweep_%s_%s", sweep, model),
          if (sweep == "within") 7.8 else 9.5, if (has_ret) 6.6 else 4.8)
    d[, `:=`(model = model, sweep = sweep, s = NULL)]
    rbind(.across(d, "value", c("model", "sweep", "alpha", "scenario", "measure")),
          raw[, .(model = model, sweep = "raw", alpha = NA_real_, scenario, measure,
                  n_seeds = NA_integer_, mean = value, sd = NA_real_,
                  min = NA_real_, max = NA_real_)])
}


# 5. The three settings under a between-group bias ---------------------------

plot_bias_settings <- function(model, effect = 0.15) {
    arms <- function(file) {
        b <- .read(model, "bias_parametric", file)
        w <- .read(model, "bias_within_only", file)
        if (is.null(b) || is.null(w)) return(NULL)
        rbind(b[method == "raw"][, arm := "raw"],
              w[method == "SMFnorm"][, arm := "within"],
              b[method == "SMFnorm"][, arm := "both"], fill = TRUE)
    }
    n <- arms("null_by_seed.csv")
    s <- arms("spikein_by_seed.csv")
    if (is.null(n) || is.null(s)) return(NULL)
    s <- s[abs(effect_size - effect) < 1e-8]
    d <- rbind(n[, .(seed, scenario, arm, measure = "fp", value = as.numeric(FP))],
               s[, .(seed, scenario = efficiency_scenario, arm,
                     measure = "sensitivity", value = sensitivity)])
    d[, `:=`(a = .lab(arm, arm_labels), s = .lab(scenario, scenario_labels))]
    mean_d <- d[, .(value = mean(value)), by = .(measure, s, a)]
    dodge <- position_dodge(width = 0.55)
    panel <- function(meas, ylab, title, log = FALSE) {
        p <- ggplot(d[measure == meas], aes(s, value, colour = a, shape = a, group = a)) +
            geom_point(position = dodge, size = 0.9, alpha = 0.45) +
            geom_point(data = mean_d[measure == meas], position = dodge, size = 2.6) +
            scale_colour_manual(values = arm_colors, drop = FALSE) +
            scale_shape_manual(values = arm_shapes, drop = FALSE) +
            labs(x = NULL, y = ylab, title = title) +
            theme_ms() + theme(plot.title = element_text(size = rel(0.95)))
        if (log) {
            p + scale_y_continuous(
                trans = scales::pseudo_log_trans(base = 10, sigma = 1),
                breaks = c(0, 10, 100, 1000, 10000), labels = scales::comma)
        } else {
            p + scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25))
        }
    }
    p <- panel("fp", "False-positive calls (null, log scale)",
               "False calls when the groups do not differ", log = TRUE) +
        panel("sensitivity", "Share of planted regions called",
              sprintf("Planted regions found (difference %.2f)", effect)) +
        plot_layout(guides = "collect") +
        plot_annotation(
            title = "Within-group normalization alone does not remove a between-group bias",
            subtitle = paste0(tools::toTitleCase(model), " efficiency model. ",
                              "Large symbols: mean of ", uniqueN(d$seed),
                              " seeds; small: each seed."),
            theme = theme_ms()) &
        theme(legend.position = "bottom")
    .save(p, paste0("fig_bias_settings_", model), 9, 4)
    d[, model := model]
    .across(d, "value", c("model", "scenario", "arm", "measure"))
}


# 6. Random per-sample efficiency --------------------------------------------

# The larger run (more seeds, raw and SMFnorm only) when it exists.
random_dir <- Sys.getenv("SMFSIM_RANDOM", local({
    big <- file.path(dirname(base), "random_efficiency_50")
    if (dir.exists(big)) big else file.path(dirname(base), "random_efficiency")
}))
# SD of the distribution drawn from, and the CV the truncated draws have.
random_labels <- c(random_sd05 = "Efficiency SD 0.05 (CV 0.06)",
                   random_sd10 = "Efficiency SD 0.10 (CV 0.12)",
                   random_sd15 = "Efficiency SD 0.15 (CV 0.17)")

# One row per seed (one simulated experiment), scenario and method: the gap
# between the group mean efficiencies that chance produced, null false
# positives and sensitivity at `effect`. SMFnorm appears twice.
.random_data <- function(model, effect = 0.15) {
    out <- list()
    for (d in Sys.glob(file.path(random_dir, model, "seed_*"))) {
        ef <- file.path(d, "random_between", "random_efficiencies.csv")
        if (!file.exists(ef)) next
        gap <- fread(ef)[, .(gap = mean(efficiency[group == "A"]) -
                                 mean(efficiency[group == "B"])), by = scenario]
        one <- function(block, relabel = NULL) {
            nf <- file.path(d, block, "null_simulation_results.csv")
            sf <- file.path(d, block, "spikein_simulation_results.csv")
            if (!file.exists(nf) || !file.exists(sf)) return(NULL)
            n <- fread(nf)[, .(scenario, method, FP)]
            sp <- fread(sf)[abs(effect_size - effect) < 1e-8,
                            .(scenario = efficiency_scenario, method,
                              sensitivity)]
            x <- merge(n, sp, by = c("scenario", "method"))
            if (!is.null(relabel)) x <- x[method == "SMFnorm"][, method := relabel]
            x
        }
        x <- rbind(one("random_between"), one("random_within", "SMFnorm_within"))
        if (is.null(x)) next
        x <- merge(x, gap, by = "scenario")
        x[, seed := as.integer(sub("^seed_", "", basename(d)))]
        out[[length(out) + 1]] <- x
    }
    rbindlist(out)
}

plot_random <- function(model, effect = 0.15) {
    d <- .random_data(model, effect)
    if (!nrow(d)) return(NULL)
    arm_of <- c(raw = "raw", SMFnorm_within = "within", SMFnorm = "both")
    dd <- d[method %in% names(arm_of)]
    dd[, `:=`(a = .lab(arm_of[method], arm_labels),
              s = .lab(scenario, random_labels), agap = abs(gap))]
    panel <- function(y, ylab, log = FALSE, last = FALSE) {
        p <- ggplot(dd, aes(agap, .data[[y]], colour = a, shape = a)) +
            geom_point(size = 1.8, alpha = 0.85) +
            facet_grid(. ~ s) +
            scale_colour_manual(values = arm_colors, drop = FALSE) +
            scale_shape_manual(values = arm_shapes, drop = FALSE) +
            labs(x = if (last) "Chance gap between the group mean efficiencies"
                     else NULL, y = ylab) +
            theme_ms() + theme(panel.spacing = unit(14, "pt"),
                               panel.grid.major.x = element_line(colour = grid_col,
                                                                 linewidth = 0.3))
        if (!last) p <- p + theme(axis.text.x = element_blank())
        else p <- p + theme(strip.text = element_blank())
        if (log) {
            p + scale_y_continuous(
                trans = scales::pseudo_log_trans(base = 10, sigma = 1),
                breaks = c(0, 10, 100, 1000, 10000), labels = scales::comma)
        } else {
            p + scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25))
        }
    }
    p <- panel("FP", "False-positive calls\n(null, log scale)", log = TRUE) /
        panel("sensitivity", sprintf("Planted regions called\n(difference %.2f)",
                                     effect), last = TRUE) +
        plot_layout(guides = "collect") +
        plot_annotation(
            title = "With random sample efficiencies, false calls follow the chance gap between groups",
            subtitle = paste0(
                "Every sample's efficiency drawn from one distribution, whichever group it is in.\n",
                "Each symbol is one simulated experiment (",
                max(dd[, uniqueN(seed), by = scenario]$V1), " per panel). ",
                tools::toTitleCase(model), " model."),
            theme = theme_ms()) &
        theme(legend.position = "bottom")
    .save(p, paste0("fig_random_efficiency_", model),
          2.2 + 2.8 * uniqueN(dd$scenario), 5.4)
    d[, model := model]
    setcolorder(d, c("model", "scenario", "seed", "gap", "method"))
    setorder(d, scenario, seed, method)
    d[]
}


# 7. Real-data null ----------------------------------------------------------

# Every 2-vs-2 split of one condition's replicates: the two halves are the
# same biology, so every call is false. One point per split and setting.
plot_real_null <- function() {
    f <- file.path(Sys.getenv("SMFSIM_REAL_NULL",
                              file.path(dirname(base), "real_null_M1")),
                   "real_null_fp.csv")
    if (!file.exists(f)) return(NULL)
    d <- fread(f)
    arm_of <- c(raw = "raw", `SMFnorm w1.0 btw-off` = "within",
                `SMFnorm w1.0 btw1.0` = "both")
    d <- d[arm %in% names(arm_of)]
    d[, a := .lab(arm_of[arm], arm_labels)]
    d[, rel_gap := rate_gap / ((mean_rate_A + mean_rate_B) / 2)]
    setorder(d, rel_gap)
    d[, s := sprintf("%s\ngap %.0f%%", gsub("M1", "", gsub(" vs ", "\nvs ", split_label)),
                     100 * rel_gap)]
    d[, s := factor(s, levels = unique(s))]
    p <- ggplot(d, aes(s, FP, colour = a, shape = a, group = a)) +
        geom_point(position = position_dodge(width = 0.5), size = 2.8) +
        scale_y_continuous(trans = scales::pseudo_log_trans(base = 10, sigma = 1),
                           breaks = c(0, 10, 100, 1000, 10000),
                           labels = scales::comma) +
        scale_colour_manual(values = arm_colors, drop = FALSE) +
        scale_shape_manual(values = arm_shapes, drop = FALSE) +
        labs(x = "Split of the four M1 replicates (gap in mean methylation between the halves)",
             y = "False-positive calls (log scale)",
             title = "Real data: replicates of one condition split two against two",
             subtitle = "Both halves are the same biology, so every call is false.") +
        theme_ms()
    .save(p, "fig_real_null", 6.5, 4.2)
    d[, .(split_label, rate_gap = signif(rate_gap, 3), relative_gap = signif(rel_gap, 3),
          setting = arm_of[arm], FP, n_tests)]
}


# 8. Main-text figures --------------------------------------------------------

# The figures above, combined into the main-text figures: no titles (the
# legends carry them), panel letters, 7.2 in wide.
.bare <- function(p) {
    if (inherits(p, "patchwork")) {
        p$patches$annotation$title <- NULL
        p$patches$annotation$subtitle <- NULL
        p
    } else {
        p + labs(title = NULL, subtitle = NULL)
    }
}
.get <- function(name) {
    if (exists(name, envir = built, inherits = FALSE)) .bare(get(name, envir = built))
}
.tagged <- function(p) {
    p + plot_annotation(tag_levels = "A") &
        theme(plot.tag = element_text(face = "bold", size = 11))
}
.no_legend <- function(p) {
    if (inherits(p, "patchwork")) p & theme(legend.position = "none")
    else p + theme(legend.position = "none")
}

plot_main <- function(model) {
    # Benchmark: false positives and sensitivity, all methods. One legend.
    a <- .get(paste0("fig_null_false_positives_", model))
    b <- .get(paste0("main_sensitivity_", model))
    if (!is.null(a) && !is.null(b)) {
        p <- wrap_plots(.no_legend(a), b, ncol = 1, heights = c(1, 0.8))
        .save(.tagged(p), paste0("fig_main_benchmark_", model), 7.2, 6.2)
    }
    # Why the between-group step matters: random efficiencies and real data.
    r <- .get(paste0("fig_random_efficiency_", model))
    n <- .get("fig_real_null")
    if (!is.null(r) && !is.null(n) && model == "multiplicative") {
        n <- n + labs(x = "Split of the four replicates (relative gap in mean methylation)",
                      y = "False-positive calls\n(log scale)")
        p <- wrap_plots(.no_legend(r), n, ncol = 1, heights = c(2.2, 1))
        .save(.tagged(p), paste0("fig_main_efficiency_gap_", model), 7.2, 7.4)
    }
    # What the between-group step costs: broad biological differences. The
    # y axes say what each panel is, so the panel titles go too.
    br <- .get(paste0("fig_broad_tradeoff_", model))
    if (!is.null(br)) {
        br[[3]] <- br[[3]] + labs(y = "Planted regions called\n(difference 0.15)")
        br <- br &
            scale_x_discrete(labels = function(x) sub(
                "30%, with\nefficiency bias", "30% +\nbias", x, fixed = TRUE)) &
            labs(title = NULL, x = "Share of genome that differs") &
            theme(legend.position = "bottom")
        .save(.tagged(br), paste0("fig_main_broad_tradeoff_", model), 7.2, 3.5)
    }
}


# 9. Supplementary figures ------------------------------------------------------

# The supplementary figures, in the order the text cites them: the figures
# above without their titles, written as fig_supp_S<n>_<name>. Width and
# height in inches.
supplement <- list(
    list("fig_main_benchmark_logit",                   "benchmark_logit",        7.2, 6.2),
    list("fig_sensitivity_direction_multiplicative",   "sensitivity_direction",  7.2, 3.6),
    list("fig_spikein_sensitivity_multiplicative",     "sensitivity_cut",        7.2, 4.3),
    list("fig_bias_settings_multiplicative",           "bias_settings",          7.2, 3.5),
    list("fig_main_broad_tradeoff_logit",              "broad_tradeoff_logit",   7.2, 3.5),
    list("fig_alpha_sweep_within_multiplicative",      "alpha_within",           7.2, 4.5),
    list("fig_alpha_sweep_between_multiplicative",     "alpha_between",          9.5, 6.3),
    list("fig_spikein_sensitivity_within_multiplicative", "sensitivity_within",  7.2, 4.3))

plot_supplement <- function() {
    old <- list.files(out_dir, pattern = "^fig_supp_S[0-9]+_", full.names = TRUE)
    if (length(old)) file.remove(old)
    index <- list()
    n <- 0L
    for (f in supplement) {
        p <- .get(f[[1]])
        if (is.null(p)) next
        n <- n + 1L
        # Panel titles go too; the axes and the legend say what each panel is.
        if (inherits(p, "patchwork")) p <- p & labs(title = NULL)
        name <- sprintf("fig_supp_S%d_%s", n, f[[2]])
        .save(p, name, f[[3]], f[[4]])
        index[[n]] <- data.table(figure = paste0("S", n), file = name, source = f[[1]])
    }
    if (length(index)) {
        fwrite(rbindlist(index), file.path(out_dir, "supplementary_figures.csv"))
    }
}


# Run -----------------------------------------------------------------------

tabs <- list(null = list(), sens = list(), broad = list(), alpha = list(),
             bias = list(), direction = list())
random_tab <- list()
for (model in models) {
    message("\n== ", model)
    tabs$null[[model]] <- plot_null(model)
    tabs$sens[[paste(model, "bias")]] <- plot_sensitivity(
        model, "bias_parametric", paste0("fig_spikein_sensitivity_", model),
        "Detecting planted differences under a between-group efficiency bias",
        note = "within + between")
    plot_sensitivity(model, "bias_parametric", paste0("main_sensitivity_", model),
                     NULL, measures = "called", write = FALSE)
    tabs$sens[[paste(model, "within")]] <- plot_sensitivity(
        model, "control_within", paste0("fig_spikein_sensitivity_within_", model),
        "Detecting planted differences when efficiency differs within groups",
        note = .within_note(model))
    tabs$direction[[model]] <- plot_direction(model)
    tabs$broad[[model]] <- plot_broad(model)
    tabs$bias[[model]] <- plot_bias_settings(model)
    random_tab[[model]] <- plot_random(model)
    for (sweep in c("within", "between")) {
        tabs$alpha[[paste(model, sweep)]] <- plot_alpha(model, sweep)
    }
}

.write <- function(x, name) {
    x <- rbindlist(x, fill = TRUE)
    if (!nrow(x)) return(invisible())
    x <- unique(x)
    num <- c("mean", "sd", "min", "max")
    x[, (num) := lapply(.SD, signif, 4), .SDcols = num]
    fwrite(x, file.path(out_dir, name))
    message("  wrote ", name)
}
real_null_tab <- plot_real_null()
if (!is.null(real_null_tab)) {
    fwrite(real_null_tab, file.path(out_dir, "table_real_null.csv"))
    message("  wrote table_real_null.csv")
}
message("\n== main-text figures")
for (model in models) plot_main(model)
message("\n== supplementary figures")
plot_supplement()
message("\n== tables")
.write(tabs$null,  "table_null_false_positives.csv")
.write(tabs$sens,  "table_spikein_sensitivity.csv")
.write(tabs$direction, "table_sensitivity_direction.csv")
.write(tabs$broad, "table_broad_tradeoff.csv")
.write(tabs$alpha, "table_alpha_sweep.csv")
.write(tabs$bias,  "table_bias_settings.csv")
random_tab <- rbindlist(random_tab, fill = TRUE)
if (nrow(random_tab)) {
    fwrite(random_tab, file.path(out_dir, "table_random_efficiency.csv"))
    message("  wrote table_random_efficiency.csv")
}
