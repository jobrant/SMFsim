#!/usr/bin/env Rscript

# diagnose_old_configuration.R
#
# Why did within-group normalization look much better than raw data early in
# this project, and only marginally better now? Rerun the within-group
# scenarios (mild, moderate, severe; matched group means) on chr1 under the
# benchmark as it stood at earlier dates, changing one thing at a time up to
# the current design. SMFnorm runs its within-group step only throughout.
#
#   1 may         2026-05: clone pseudo-groups (both built from the same
#                 replicates), pure binomial noise, within_alpha 0.5, BH over
#                 the segments metilene emits at -d 0.1, every spike-in effect
#                 in group B, spike-ins in the densest regions
#   2 june        2026-06: parametric pseudo-groups, overdispersion s = 26;
#                 the rest as (1)
#   3 june_q      (2) with the current significance path: BH over every test
#                 metilene performs, then |difference| >= 0.1
#   4 oct_noise   (3) with the current noise model (s = 128, shared-fragment
#                 noise), spike-ins split between groups and stratified by
#                 density; within_alpha still 0.5
#   5 current     (4) with within_alpha 1
#
# Usage, from the manuscript root:
#   Rscript SMFsim/inst/scripts/diagnose_old_configuration.R <1-5 | name>
#   Rscript SMFsim/inst/scripts/diagnose_old_configuration.R summary
# As a SLURM array, the configuration is taken from SLURM_ARRAY_TASK_ID.
#
# Output: <base>/<name>/{null,spikein}_simulation_results.csv, and from the
# summary run <base>/old_configuration_summary.csv. <base> is
# SMFSIM_OUTPUT or results/old_configuration.

if (requireNamespace("devtools", quietly = TRUE) && file.exists("SMFsim/DESCRIPTION")) {
    suppressMessages(devtools::load_all("SMFsim/", quiet = TRUE))
} else {
    library(SMFsim)
}
suppressMessages(library(data.table))

base <- Sys.getenv("SMFSIM_OUTPUT", "results/old_configuration")

old_q <- list(metilene_min_diff = 0.1, metilene_q_source = "BH",
              metilene_min_effect = 0)
old_spikein <- list(spikein_groups = "B", spikein_density = "densest")
configs <- list(
    may = c(list(sim_mode = "clone", dispersion_s = Inf, fragment_rho = 0,
                 within_alpha = 0.5), old_q, old_spikein),
    june = c(list(sim_mode = "parametric", dispersion_s = 26, fragment_rho = 0,
                  within_alpha = 0.5), old_q, old_spikein),
    june_q = c(list(sim_mode = "parametric", dispersion_s = 26, fragment_rho = 0,
                    within_alpha = 0.5), old_spikein),
    oct_noise = list(within_alpha = 0.5),
    current = list()
)
config_labels <- c(
    may = "1. May: clone groups, binomial noise, alpha 0.5, old q-values",
    june = "2. June: parametric groups, s = 26",
    june_q = "3. + current q-values and effect cut",
    oct_noise = "4. + current noise and spike-in design (alpha 0.5)",
    current = "5. Current (alpha 1)")

args <- commandArgs(trailingOnly = TRUE)
which_cfg <- if (length(args)) args[1] else Sys.getenv("SLURM_ARRAY_TASK_ID")
if (!nzchar(which_cfg)) {
    stop("Name a configuration (1-", length(configs), ", ",
         paste(names(configs), collapse = ", "), ") or 'summary'.", call. = FALSE)
}


# Summary -------------------------------------------------------------------

if (identical(which_cfg, "summary")) {
    out <- list()
    for (nm in names(configs)) {
        nf <- file.path(base, nm, "null_simulation_results.csv")
        sf <- file.path(base, nm, "spikein_simulation_results.csv")
        if (!file.exists(nf) || !file.exists(sf)) {
            message("  (no results for ", nm, ")")
            next
        }
        n <- fread(nf)[, .(scenario, method, measure = "null_FP",
                           value = as.numeric(FP))]
        s <- fread(sf)
        s <- rbind(
            s[, .(scenario = efficiency_scenario, method,
                  measure = sprintf("sensitivity_%.2f", effect_size),
                  value = sensitivity)],
            s[, .(scenario = efficiency_scenario, method,
                  measure = sprintf("spikein_FP_%.2f", effect_size),
                  value = as.numeric(FP))])
        out[[nm]] <- rbind(n, s)[, configuration := config_labels[[nm]]]
    }
    if (!length(out)) stop("No results under ", base, call. = FALSE)
    res <- rbindlist(out)
    wide <- dcast(res, configuration + scenario + measure ~ method,
                  value.var = "value")
    fwrite(wide, file.path(base, "old_configuration_summary.csv"))
    message("wrote ", file.path(base, "old_configuration_summary.csv"))
    op <- options(width = 200, datatable.print.nrows = 500)
    for (m in c("null_FP", "sensitivity_0.15", "spikein_FP_0.15")) {
        cat("\n==", m, "\n")
        print(wide[measure == m][, measure := NULL])
    }
    options(op)
    quit(save = "no")
}


# One configuration -----------------------------------------------------------

if (grepl("^[0-9]+$", which_cfg)) {
    i <- as.integer(which_cfg)
    if (i < 1 || i > length(configs)) {
        stop("Configuration index ", i, " is outside 1-", length(configs), ".",
             call. = FALSE)
    }
    which_cfg <- names(configs)[i]
}
if (!which_cfg %in% names(configs)) {
    stop("Unknown configuration '", which_cfg, "'. Valid: ",
         paste(names(configs), collapse = ", "), call. = FALSE)
}
message("Configuration: ", config_labels[[which_cfg]])

# Data location comes from SMFSIM_DATA_DIR / SMFSIM_SAMPLE_SHEET (jobs/env.sh).
config <- parse_args(character(0))
config$metilene_path       <- "/apps/metilene/0.2.8/metilene"
config$wt_group_id         <- "M1"
config$chr_pattern         <- "^(chr)?1$"
config$standard_chr_only   <- TRUE
config$seed                <- 42L
config$scenarios           <- c("mild", "moderate", "severe")
config$effect_sizes        <- c(0.10, 0.15, 0.20, 0.30)
config$methods             <- c("raw", "downsampled", "SMFnorm")
config$rate_between_groups <- FALSE          # within-group step only
config$metilene_min_cpg    <- 10
# Shorter test runs: SMFSIM_SCENARIOS / SMFSIM_EFFECTS (comma-separated).
if (nzchar(Sys.getenv("SMFSIM_SCENARIOS"))) {
    config$scenarios <- trimws(strsplit(Sys.getenv("SMFSIM_SCENARIOS"), ",")[[1]])
}
if (nzchar(Sys.getenv("SMFSIM_EFFECTS"))) {
    config$effect_sizes <- as.numeric(strsplit(Sys.getenv("SMFSIM_EFFECTS"), ",")[[1]])
}
config[names(configs[[which_cfg]])] <- configs[[which_cfg]]
config$output_dir <- file.path(base, which_cfg)

if (file.exists(file.path(config$output_dir, "spikein_simulation_results.csv")) &&
    !identical(Sys.getenv("SMFSIM_OVERWRITE"), "1")) {
    stop("Results already exist in ", config$output_dir,
         "; set SMFSIM_OVERWRITE=1 to replace them.", call. = FALSE)
}
dir.create(config$output_dir, recursive = TRUE, showWarnings = FALSE)
show <- c("sim_mode", "dispersion_s", "fragment_rho", "within_alpha",
          "rate_between_groups", "metilene_min_diff", "metilene_q_source",
          "metilene_min_effect", "spikein_groups", "spikein_density")
for (k in show) message(sprintf("  %-22s %s", k, format(config[[k]])))

wt_reps <- prepare_wt_replicates(config)
# The old significance path warns on purpose (BH over a pre-filtered subset).
null <- withCallingHandlers(
    run_null_simulation(wt_reps, config),
    warning = function(w) if (grepl("q_source = 'BH' with min_diff",
                                    conditionMessage(w))) invokeRestart("muffleWarning"))
spk <- withCallingHandlers(
    run_spikein_simulation(wt_reps, config),
    warning = function(w) if (grepl("q_source = 'BH' with min_diff",
                                    conditionMessage(w))) invokeRestart("muffleWarning"))
saveRDS(list(null = null, spikein = spk, config = config),
        file.path(config$output_dir, "results.rds"))
message("\nDONE: ", config_labels[[which_cfg]], " -> ", config$output_dir)
