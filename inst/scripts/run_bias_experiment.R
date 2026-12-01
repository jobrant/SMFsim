#!/usr/bin/env Rscript

# run_bias_experiment.R
#
# Non-interactive driver for the between-group efficiency-bias benchmark.
# Designed for batch execution on an HPC node, e.g. from the package root:
#
#   Rscript inst/scripts/run_bias_experiment.R
#
# It runs three logical blocks and writes, under <base_output>/<block>/:
#   - null_simulation_results.csv        (FP counts by scenario x method)
#   - spikein_simulation_results.csv     (TP/FP/FN + metrics)
#   - <block>_results.rds                (list(null=, spikein=, config=))
# plus an all_blocks.rds at the top level.
#
# The blocks:
#   control_within  -- matched-mean within-group variation (specificity control)
#   control_within_only -- optional: the control_within scenarios and data
#                      with SMFnorm's between-group step OFF (SMFnorm only),
#                      the setting recommended when nothing technical
#                      separates the groups
#   bias_parametric -- systematic between-group efficiency bias (the artifact)
#   bias_within_only -- optional: the bias_parametric scenarios and data with
#                      SMFnorm's between-group step OFF (SMFnorm only): what
#                      within-group normalization alone does to a
#                      between-group bias
#   bias_clone      -- optional: same bias under the old clone mode, for contrast
#   broad_between   -- optional: genuine broad differences between the groups
#                      (1 Mb domains over 10, 30 or 50% of the genome), SMFnorm
#                      with its between-group step ON. Measures what that step
#                      costs: how much of a real broad difference it removes.
#   broad_within    -- optional: the same scenarios and data with the
#                      between-group step OFF (SMFnorm only; the other methods
#                      do not depend on it, so read them from broad_between).
#
#   random_between  -- optional: every sample's efficiency drawn from one
#                      distribution, whichever group it is in (scenarios
#                      random_sd05, random_sd10, random_sd15): no built-in bias, no forced
#                      matching. The draw depends on the seed, so each seed is
#                      one experiment; run many. SMFnorm with its
#                      between-group step ON. The draws are saved in
#                      random_efficiencies.csv.
#   random_within   -- optional: the same with the between-group step OFF
#                      (SMFnorm only).
#
# control_within_only, bias_within_only, the broad_* blocks and the random_*
# blocks run only when named in SMFSIM_BLOCKS. The broad tables
# report calls inside the genuine domains separately: `domain_retained` is the
# fraction of detectable 2 kb domain windows with a call, `domain_calls` their
# number, and FP counts only calls outside the domains.
#
# Replicate noise (dispersion_s, fragment_rho) comes from
# inst/scripts/calibrate_replicate_noise.R (earlier: s = 26 from diagnose_variance.R).

# --- Load package --------------------------------------------------------
if (requireNamespace("devtools", quietly = TRUE) && file.exists("SMFsim/DESCRIPTION")) {
    devtools::load_all("SMFsim/")
} else {
    library(SMFsim)
}

# === EDIT THESE FOR YOUR ENVIRONMENT =====================================
config <- parse_args()
# Input location comes from parse_args(): SMFSIM_DATA_DIR / SMFSIM_SAMPLE_SHEET,
# or --data_dir / --sample_sheet, else data/allc_methylseq4.2_clip5 and
# data/sample_sheet.csv.
config$metilene_path <- "/apps/metilene/0.2.8/metilene"
config$wt_group_id   <- "M1"
# Override with SMFSIM_OUTPUT (e.g. for robustness runs) instead of editing this.
base_output          <- Sys.getenv("SMFSIM_OUTPUT", "results/bias_experiment")

# Optional extra runs / outputs (off by default to keep the job lean).
RUN_CLONE_BASELINE <- FALSE   # rerun bias scenarios under clone mode for contrast
MAKE_FIGURES       <- TRUE   # generate manuscript figures after each block
# NOTE: do not set SMFSIM_ALLOW_METHOD_FAILURE here. ComBatMet's refusal on the
# aligned_* scenarios (perfect batch/group confounding) is now signalled as
# INAPPLICABLE and skipped automatically -- see .method_inapplicable() -- so the
# override is no longer needed to get past it. Setting it globally would also
# let a genuine SMFnorm failure through silently, which is how the 2026-09-02
# run finished with SMFnorm absent from every block.
# =========================================================================

# --- Simulation settings (shared across blocks) --------------------------
config$sim_mode          <- "parametric"            # independent group construction
config$dispersion_s      <- 128  # calibrate_replicate_noise.R, M1 (2026-10-28); was 26
config$effect_sizes      <- c(0.10, 0.15, 0.20, 0.30)
# One seed per run. Set SMFSIM_SEED to run another (and SMFSIM_OUTPUT to keep
# its results apart). The seeds array job in inst/slurm/ runs several, and
# inst/scripts/summarize_seeds.R combines them.
seed_env <- trimws(Sys.getenv("SMFSIM_SEED"))
config$seed <- if (nzchar(seed_env)) {
    s <- suppressWarnings(as.integer(seed_env))
    if (is.na(s)) stop("SMFSIM_SEED must be a whole number, got '", seed_env, "'.",
                       call. = FALSE)
    s
} else 42L
message("Seed: ", config$seed)
config$standard_chr_only <- TRUE
config$metilene_min_cpg  <- 10
# SMFSIM_METHODS (comma-separated) restricts the methods, e.g. SMFnorm alone
# for a sweep over --max_quantiles, which no other method depends on.
methods_env <- trimws(Sys.getenv("SMFSIM_METHODS"))
config$methods <- if (nzchar(methods_env)) {
    trimws(strsplit(methods_env, ",")[[1]])
} else {
    c("raw", "downsampled", "SMFnorm", "ComBatMet_balanced", "ComBatMet_median")
}
message("Methods: ", paste(config$methods, collapse = ", "))

# SMFSIM_SCENARIOS (comma-separated) restricts every block to the scenarios
# named, e.g. the bias scenarios plus broad_30 for the alpha sweep. A block
# left with no scenario is skipped.
scenarios_env <- trimws(Sys.getenv("SMFSIM_SCENARIOS"))
only_scenarios <- if (nzchar(scenarios_env)) {
    trimws(strsplit(scenarios_env, ",")[[1]])
} else NULL
if (!is.null(only_scenarios)) {
    unknown_sc <- setdiff(only_scenarios, names(get_efficiency_scenarios()))
    if (length(unknown_sc)) {
        stop("SMFSIM_SCENARIOS names unknown scenario(s): ",
             paste(unknown_sc, collapse = ", "), call. = FALSE)
    }
    message("Scenarios: ", paste(only_scenarios, collapse = ", "))
}

# --- Which blocks to run ------------------------------------------------
# All of them by default. To rerun a subset -- e.g. after changing only the
# between-group scenarios -- name them in SMFSIM_BLOCKS:
#
#   SMFSIM_BLOCKS=bias_parametric Rscript SMFsim/inst/scripts/run_bias_experiment.R
#
# Each block writes only under <base_output>/<block>/, so a subset rerun leaves
# the other blocks' results untouched, and all_blocks.rds is rebuilt at the end
# from whatever block results are on disk.
known_blocks <- c("control_within", "control_within_only", "bias_parametric",
                  "bias_within_only", "bias_clone", "broad_between", "broad_within",
                  "random_between", "random_within")
default_blocks <- c("control_within", "bias_parametric",
                    if (RUN_CLONE_BASELINE) "bias_clone")

blocks_env <- trimws(Sys.getenv("SMFSIM_BLOCKS"))
run_blocks <- if (nzchar(blocks_env)) {
    trimws(strsplit(blocks_env, ",")[[1]])
} else {
    default_blocks
}
unknown <- setdiff(run_blocks, known_blocks)
if (length(unknown)) {
    stop("SMFSIM_BLOCKS names unknown block(s): ", paste(unknown, collapse = ", "),
         ". Valid: ", paste(known_blocks, collapse = ", "), call. = FALSE)
}
message("Blocks to run: ", paste(run_blocks, collapse = ", "))

# --- Guard: never silently overwrite a previous run ----------------------
# Every block writes under a fixed path, so re-running lands on top of whatever
# is already there and destroys it in place. That is how an earlier run was
# lost -- not by anyone deleting it. Abort instead, and require the overwrite
# to be deliberate. Checked per block, so rerunning one block only requires
# archiving that block's directory.
#
# To overwrite on purpose:  SMFSIM_OVERWRITE=1 Rscript inst/scripts/run_bias_experiment.R
overwrite_ok <- identical(Sys.getenv("SMFSIM_OVERWRITE"), "1")

occupied <- Filter(function(b) {
    d <- file.path(base_output, b)
    dir.exists(d) && length(list.files(d, all.files = TRUE, no.. = TRUE)) > 0
}, run_blocks)

if (length(occupied)) {
    paths <- normalizePath(file.path(base_output, occupied), mustWork = FALSE)
    if (!overwrite_ok) {
        stop(sprintf(
            paste0("Output for these blocks already exists and is not empty:\n  %s\n",
                   "Refusing to overwrite a previous run. Archive each under a ",
                   "dated name (e.g. mv %s %s_$(date +%%F)_superseded), point ",
                   "`base_output` at a new path, or re-run with ",
                   "SMFSIM_OVERWRITE=1 to overwrite deliberately."),
            paste(paths, collapse = "\n  "), paths[1], paths[1]),
            call. = FALSE)
    }
    message("SMFSIM_OVERWRITE=1 set -- overwriting existing results in:\n  ",
            paste(paths, collapse = "\n  "))
}

dir.create(base_output, recursive = TRUE, showWarnings = FALSE)

# --- Load and prepare source replicates once -----------------------------
wt_reps <- prepare_wt_replicates(config)

# --- Block runner --------------------------------------------------------
# Each block gets its own output_dir so per-run summary CSVs do not collide.
run_block <- function(block, scenarios, rate_between,
                      sim_mode = config$sim_mode, do_spikein = TRUE,
                      methods = NULL) {
    if (!is.null(only_scenarios)) {
        scenarios <- intersect(scenarios, only_scenarios)
        if (!length(scenarios)) {
            message("\nBlock ", block, " skipped: none of its scenarios is in ",
                    "SMFSIM_SCENARIOS.")
            return(invisible(NULL))
        }
    }
    cfg <- config
    if (!is.null(methods)) cfg$methods <- methods
    cfg$scenarios           <- scenarios
    cfg$rate_between_groups <- rate_between
    cfg$sim_mode            <- sim_mode
    cfg$output_dir          <- file.path(base_output, block)
    dir.create(cfg$output_dir, recursive = TRUE, showWarnings = FALSE)

    message("\n", strrep("#", 64))
    message(sprintf("# BLOCK: %s  (mode=%s, rate_between_groups=%s)",
                    block, sim_mode, rate_between))
    message(sprintf("#   scenarios: %s", paste(scenarios, collapse = ", ")))
    message(sprintf("#   methods:   %s", paste(cfg$methods, collapse = ", ")))
    message(strrep("#", 64))

    null    <- run_null_simulation(wt_reps, cfg)
    spikein <- if (do_spikein) run_spikein_simulation(wt_reps, cfg) else NULL

    rds <- file.path(cfg$output_dir, paste0(block, "_results.rds"))
    saveRDS(list(null = null, spikein = spikein, config = cfg), rds)

    if (MAKE_FIGURES && do_spikein) {
        fig_dir <- file.path(cfg$output_dir, "figures")
        tryCatch({
            generate_all_figures(rds, fig_dir)
            generate_additional_figures(
                file.path(cfg$output_dir, "spikein_simulation_results.csv"),
                fig_dir)
        }, error = function(e)
            message("  [figures skipped] ", conditionMessage(e)))
    }

    list(null = null, spikein = spikein)
}

# --- Blocks --------------------------------------------------------------

# (1) Specificity control: matched-mean within-group variation. Parametric so
#     the null is correctly calibrated. Expect few/no DMRs for every method.
#     SMFnorm runs with its between-group step ON here; control_within_only
#     is the same scenarios and data with the step OFF (SMFnorm only), the
#     setting recommended when nothing technical separates the groups. Same
#     seed, so the two differ only in that step.
within_scenarios <- c("mild", "moderate", "severe")
if ("control_within" %in% run_blocks) {
    run_block("control_within",
              scenarios    = within_scenarios,
              rate_between = TRUE)
}
if ("control_within_only" %in% run_blocks) {
    if (!"SMFnorm" %in% config$methods) {
        message("\nBlock control_within_only skipped: it runs SMFnorm only, ",
                "and SMFnorm is not among the methods.")
    } else {
        run_block("control_within_only",
                  scenarios    = within_scenarios,
                  rate_between = FALSE,
                  methods      = "SMFnorm")
    }
}

# (2) The artifact: systematic between-group efficiency bias. rate_between_groups
#     = TRUE so SMFnorm can correct the between-group shift. Expect RAW to call
#     false positives (null) and biased DMRs (spike-in); normalization to reduce
#     them. ComBatMet_median is inapplicable in aligned_* (batch == group) and
#     runs in imbalanced_*, whose explicit efficiencies make the batch cross the
#     groups. ComBatMet_balanced runs everywhere, but its batches are
#     independent of group, so it cannot remove a between-group shift.
bias_scenarios <- c("aligned_strong", "aligned_moderate",
                    "imbalanced_strong", "imbalanced_moderate")
if ("bias_parametric" %in% run_blocks) {
    run_block("bias_parametric",
              scenarios    = bias_scenarios,
              rate_between = TRUE)
}
#     The same scenarios and data with the between-group step OFF. Expect
#     within-group normalization alone to leave the between-group gap in
#     place while tightening each group, so no better than raw, or worse.
if ("bias_within_only" %in% run_blocks) {
    if (!"SMFnorm" %in% config$methods) {
        message("\nBlock bias_within_only skipped: it runs SMFnorm only, and ",
                "SMFnorm is not among the methods.")
    } else {
        run_block("bias_within_only",
                  scenarios    = bias_scenarios,
                  rate_between = FALSE,
                  methods      = "SMFnorm")
    }
}

# (3) Optional contrast: the same bias scenarios under the old CLONE mode, to
#     show how the mis-specified (too-tight) null understates raw's FPs.
if ("bias_clone" %in% run_blocks) {
    run_block("bias_clone",
              scenarios    = c("aligned_strong", "imbalanced_strong"),
              rate_between = TRUE,
              sim_mode     = "clone")
}

# (4) The cost of the between-group step: genuine broad differences between
#     the groups. In broad_10/30/50 the efficiencies are matched, so nothing
#     technical separates the groups and every call inside a domain is real.
#     broad_30_aligned adds a between-group efficiency bias on top, the case
#     where the step both helps (the bias) and costs (the domains). Same seed,
#     so both blocks see the same simulated data and differ only in SMFnorm's
#     between-group step.
broad_scenarios <- c("broad_10", "broad_30", "broad_50", "broad_30_aligned")
if ("broad_between" %in% run_blocks) {
    run_block("broad_between",
              scenarios    = broad_scenarios,
              rate_between = TRUE)
}
if ("broad_within" %in% run_blocks) {
    if (!"SMFnorm" %in% config$methods) {
        message("\nBlock broad_within skipped: it runs SMFnorm only, and ",
                "SMFnorm is not among the methods.")
    } else {
        run_block("broad_within",
                  scenarios    = broad_scenarios,
                  rate_between = FALSE,
                  methods      = "SMFnorm")
    }
}

# (5) The ordinary experiment: per-sample efficiencies drawn at random from
#     one distribution for both groups. Nothing systematic separates the
#     groups, but with a few samples each their mean efficiencies differ by
#     chance. Both blocks see the same draw and the same simulated data.
random_scenarios <- c("random_sd05", "random_sd10", "random_sd15")
if ("random_between" %in% run_blocks) {
    run_block("random_between",
              scenarios    = random_scenarios,
              rate_between = TRUE)
}
if ("random_within" %in% run_blocks) {
    if (!"SMFnorm" %in% config$methods) {
        message("\nBlock random_within skipped: it runs SMFnorm only, and ",
                "SMFnorm is not among the methods.")
    } else {
        run_block("random_within",
                  scenarios    = random_scenarios,
                  rate_between = FALSE,
                  methods      = "SMFnorm")
    }
}

# --- Combined results ----------------------------------------------------
# Rebuilt from every block result on disk, not just the blocks run this time,
# so a subset rerun still leaves a complete all_blocks.rds.
block_keys <- c(control_within = "control",
                control_within_only = "control_within_only",
                bias_parametric = "bias",
                bias_within_only = "bias_within_only",
                bias_clone = "bias_clone", broad_between = "broad_between",
                broad_within = "broad_within", random_between = "random_between",
                random_within = "random_within")
results <- list()
for (b in names(block_keys)) {
    rds <- file.path(base_output, b, paste0(b, "_results.rds"))
    if (file.exists(rds)) {
        r <- readRDS(rds)
        results[[block_keys[[b]]]] <- list(null = r$null, spikein = r$spikein)
    }
}
saveRDS(results, file.path(base_output, "all_blocks.rds"))
message("\nDONE (ran: ", paste(run_blocks, collapse = ", "), "). Results under: ",
        normalizePath(base_output, mustWork = FALSE))
