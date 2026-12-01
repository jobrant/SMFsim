#!/usr/bin/env Rscript

# 04_run_simulation.R
# Main orchestration script for the full simulation benchmark
#
# Usage:
#   Rscript 04_run_simulation.R \
#     --data_dir path/to/allc_files \
#     --sample_sheet path/to/sample_sheet.csv \
#     --output_dir results/simulation \
#     --metilene_path metilene \
#     --scenarios mild,moderate,severe \
#     --seed 42
#
# Updated run_spikein_simulation for 04_run_simulation.R
#
# Key changes:
# 1. Uses per-replicate efficiency vectors from get_efficiency_scenarios()
# 2. rate_between_groups = TRUE by default (see parse_args())
# 3. Dense region selection for spike-in placement


# Configuration -----------------------------------------------------------

#' Parse command line arguments or use defaults
#'
#' @param args Character vector of `--key value` pairs. Defaults to the process
#'   command line; pass explicitly to build a config programmatically or to test
#'   option handling without a subprocess.
#' @export
parse_args <- function(args = commandArgs(trailingOnly = TRUE)) {

  # Defaults — adjust these to your local setup
  config <- list(
    # Input location. SMFSIM_DATA_DIR and SMFSIM_SAMPLE_SHEET set these for a
    # whole run without editing any script; --data_dir / --sample_sheet
    # override both.
    data_dir      = Sys.getenv("SMFSIM_DATA_DIR", "data/allc_methylseq4.2_clip5"),
    sample_sheet  = Sys.getenv("SMFSIM_SAMPLE_SHEET", "data/sample_sheet.csv"),
    # Regex of chromosomes to keep, e.g. "^(chr)?1$" for a quick chr1 run.
    # NULL = all standard chromosomes (see prepare_wt_replicates()).
    chr_pattern   = NULL,
    output_dir    = "results/simulation",
    metilene_path = "/apps/metilene/0.2.8/metilene",
    scenarios     = c("mild", "moderate", "severe"),
    effect_sizes  = c(0.10, 0.15, 0.20, 0.30),
    n_spikein_regions = 300,
    region_width_bp   = 2000,
    max_median_spacing = 200,
    min_sites = 10, 
    # Where spike-in regions are placed. "stratified" samples regions evenly
    # from spikein_density_strata strata of site density (default 3: low,
    # medium, high), and sensitivity is also reported per stratum. "densest"
    # is the original design: the densest regions genome-wide, where every
    # method detected nearly everything.
    spikein_density = "stratified",
    spikein_density_strata = 3L,
    # Source group: its samples must be separate labeling reactions of one
    # condition. M1 has four. (The earlier default, PrEC from the public
    # NOMe-seq data, is one library sequenced three times, not replicates.)
    wt_group_id       = "M1",
    seed              = 42,
    # "ComBatMet" = ComBatMet_balanced. Add "ComBatMet_median" to also run the
    # median-split batch labelling (see .efficiency_batch()).
    methods       = c("raw", "downsampled", "SMFnorm", "ComBatMet"),
    metilene_max_dist = 300,
    metilene_min_cpg  = 10,
    # --- DMR significance -------------------------------------------------
    # Significance and effect size are assessed SEPARATELY:
    #   metilene runs with -d 0, so every tested segment is emitted;
    #   Benjamini-Hochberg is then computed in R across ALL of them;
    #   |mean_diff| is applied afterwards as its own criterion.
    # Verified 2026-07-30 that metilene's -d filters OUTPUT ONLY (the -d 0.1
    # segments are a strict subset of the -d 0 segments), so -d 0 yields the
    # same tests unfiltered. On one comparison this took the BH denominator
    # from 568 emitted segments to 32162 tested ones - the ~57x under-correction
    # that made the old min_diff>0 + q_source="BH" combination anti-conservative.
    metilene_min_diff = 0,      # metilene -d: 0 = emit every tested segment
    metilene_min_effect = 0.1,  # R-side |mean_diff| cut, applied AFTER q filtering
    metilene_qval     = 0.05,   # q-value cutoff for DMR significance
    metilene_q_source = "BH",   # "BH" (R-side, full denominator) or "metilene" (col-4 q)
    # VERIFIED 2026-07-30 via inst/scripts/diagnose_metilene_qvalues.R: metilene
    # corrects the 2D-KS p-value (column 8), NOT the MWU p-value the manual
    # claims. Backed out from a Bonferroni run: q/p_ks is constant at 985949
    # (relative spread 1e-4), matching metilene's own "Number of Tests" line,
    # while q/p_mwu ranges over ~1200 orders of magnitude.
    metilene_p_column = "2dks",
    metilene_mtc      = 2,   # metilene -c: 1 = Bonferroni, 2 = BH/FDR. Only affects
                             # the stored q_metilene column; set to 2 so it differs
                             # from q_bh by DENOMINATOR alone, as a cross-check.
    # alpha only scales site-level deviations within each rate bin; the
    # efficiency correction is applied in full at any value. alpha < 1 shrinks
    # sampling noise and inflated false positives on the real M1 2-vs-2 null
    # (2026-10-27), so both default to 1 (no shrinkage), matching SMFnorm.
    within_alpha = 1.0,
    between_alpha = 1.0,
    min_coverage = 10,
    # Keep each run's metilene input files (about 1 GB per genome-wide run;
    # a five-seed bias experiment is over 1.5 TB of them). Off by default.
    keep_metilene_input = FALSE,
    # Cap on SMFnorm's number of rate bins (SMFnorm's own default is 50).
    max_quantiles = 50L,
    # Beta precision for per-site overdispersion (Inf = pure binomial).
    # Calibrated to real M1 replicates by calibrate_replicate_noise.R after
    # removing efficiency per rate bin (2026-10-28). The earlier value, 26,
    # was ~5x too noisy: it was estimated without removing efficiency, which
    # then counted as replicate noise.
    dispersion_s = 128,
    sim_mode = "parametric",    # pseudo-group construction: "clone" or "parametric"
    # SMFnorm between-group rate step. TRUE by default: within-group
    # normalization alone keeps any efficiency difference between groups
    # while removing replicate spread, so it makes that difference look MORE
    # significant than raw (real M1 null: 22 -> 907 false positives). FALSE
    # only when conditions are expected to differ genome-wide.
    rate_between_groups = TRUE,
    # --- Replicate noise structure (parametric mode; see .draw_parametric_rep)
    # Shared-fragment noise: sites within fragment_bp share part of their
    # read-sampling noise, weight fragment_rho. Calibrated to real M1 data by
    # inst/scripts/calibrate_replicate_noise.R.
    fragment_bp   = 50L,
    fragment_rho  = 0.59,     # M1, new data, chr1 (2026-10-28): cor_50 0.331 vs real 0.332
    # Region-level biological variation between replicates (logit-scale SD per
    # bio_region_bp block). 0 = none, as in the M1 cell line; raise it as a
    # stress test for tissue- or patient-like replicates.
    bio_region_sd = 0,
    bio_region_bp = 1000L,
    # Which group carries each spike-in effect: "both" (half the regions each,
    # at random) or "B" (all in group B, the original design).
    spikein_groups = "both",
    # How labeling efficiency acts on true rates (parametric mode):
    # "multiplicative" = rate x efficiency; "logit" = shift on the logit scale
    # with the same genome-wide loss. In real data (diagnose_efficiency_shape.R)
    # a constant ratio fits 6 of 7 informative replicate pairs better; only the
    # most extreme pair, M1 N3 vs N2, fits a logit shift better. Use "logit" as
    # an alternative shape that SMFnorm's per-bin correction does not invert
    # exactly. See .apply_efficiency().
    efficiency_model = "multiplicative"
  )

  # Override from command line if provided.
  #
  # Keys are typed explicitly. Anything not listed here used to fall through to
  # a raw character assignment, so `--within_alpha 0.5` silently produced the
  # STRING "0.5" and then blew up as "non-numeric argument to binary operator"
  # deep inside SMFnorm -- potentially hours into a multi-day run. Unknown keys
  # were also silently ignored, so a typo ran the job at defaults.
  int_keys  <- c("seed", "n_spikein_regions", "region_width_bp",
                 "metilene_min_cpg", "metilene_max_dist", "min_coverage",
                 "metilene_mtc", "min_sites", "max_median_spacing",
                 "fragment_bp", "bio_region_bp", "spikein_density_strata",
                 "max_quantiles")
  num_keys  <- c("metilene_min_diff", "dispersion_s", "metilene_qval",
                 "within_alpha", "between_alpha", "metilene_min_effect",
                 "fragment_rho", "bio_region_sd")
  flag_keys <- c("rate_between_groups", "standard_chr_only",
                 "keep_metilene_input")
  csv_keys  <- c("scenarios", "methods")
  numvec_keys <- c("effect_sizes")

  .as_flag <- function(x, key) {
    v <- tolower(x)
    if (v %in% c("true", "t", "yes", "1")) return(TRUE)
    if (v %in% c("false", "f", "no", "0")) return(FALSE)
    stop(sprintf("parse_args: --%s expects true/false, got '%s'.", key, x),
         call. = FALSE)
  }
  .as_num <- function(x, key, integer = FALSE) {
    v <- suppressWarnings(if (integer) as.integer(x) else as.numeric(x))
    if (length(v) != 1L || is.na(v)) {
      stop(sprintf("parse_args: --%s expects a %s, got '%s'.",
                   key, if (integer) "whole number" else "number", x),
           call. = FALSE)
    }
    v
  }

  i <- 1
  while (i <= length(args)) {
    key <- sub("^--", "", args[i])
    if (i + 1 > length(args)) {
      stop(sprintf("parse_args: --%s given with no value.", key), call. = FALSE)
    }
    val <- args[i + 1]

    if (key %in% csv_keys) {
      config[[key]] <- strsplit(val, ",")[[1]]
    } else if (key %in% numvec_keys) {
      config[[key]] <- vapply(strsplit(val, ",")[[1]], .as_num, numeric(1),
                              key = key, USE.NAMES = FALSE)
    } else if (key %in% int_keys) {
      config[[key]] <- .as_num(val, key, integer = TRUE)
    } else if (key %in% num_keys) {
      config[[key]] <- .as_num(val, key)
    } else if (key %in% flag_keys) {
      config[[key]] <- .as_flag(val, key)
    } else if (key %in% names(config)) {
      config[[key]] <- val
    } else {
      stop(sprintf(paste0("parse_args: unknown option --%s. Valid options:\n  %s"),
                   key, paste(sort(names(config)), collapse = ", ")),
           call. = FALSE)
    }
    i <- i + 2
  }

  if (!config$efficiency_model %in% c("logit", "multiplicative")) {
    stop("parse_args: --efficiency_model must be 'logit' or 'multiplicative', ",
         "got '", config$efficiency_model, "'.", call. = FALSE)
  }
  if (!config$spikein_groups %in% c("both", "B")) {
    stop("parse_args: --spikein_groups must be 'both' or 'B', got '",
         config$spikein_groups, "'.", call. = FALSE)
  }
  if (!config$spikein_density %in% c("stratified", "densest")) {
    stop("parse_args: --spikein_density must be 'stratified' or 'densest', got '",
         config$spikein_density, "'.", call. = FALSE)
  }
  if (config$spikein_density_strata < 1) {
    stop("parse_args: --spikein_density_strata must be >= 1, got ",
         config$spikein_density_strata, ".", call. = FALSE)
  }
  if (config$max_quantiles < 1) {
    stop("parse_args: --max_quantiles must be >= 1, got ",
         config$max_quantiles, ".", call. = FALSE)
  }
  if (config$fragment_rho < 0 || config$fragment_rho >= 1) {
    stop("parse_args: --fragment_rho must be in [0, 1), got ",
         config$fragment_rho, ".", call. = FALSE)
  }
  if (config$bio_region_sd < 0) {
    stop("parse_args: --bio_region_sd must be >= 0, got ",
         config$bio_region_sd, ".", call. = FALSE)
  }

  return(config)
}


# Data preparation --------------------------------------------------------

#' Load WT replicates and prepare for simulation
#'
#' Non-standard contigs (e.g. `*_random`, `Un_*`) break the numeric site id used
#' by `find_shared_sites()` and can leave replicates with mismatched row counts.
#' By default this filters to standard chromosomes before shared-site filtering
#' (override the pattern with `config$chr_pattern`, or disable with
#' `config$standard_chr_only = FALSE`), then verifies all replicates are aligned.
#'
#' @param config Configuration list from parse_args().
#' @return Named list of WT replicate data.tables (aligned, post shared-site
#'   filtering).
#' @export
prepare_wt_replicates <- function(config) {
  message("\n", strrep("=", 60))
  message("STEP 0: Loading and preparing WT replicates")
  message(strrep("=", 60))

  # Apply min_coverage at read time so the coverage filter happens before any
  # downstream step (standard-chr filter, find_shared_sites, pseudo-group
  # construction). SMFnorm::load_data() filters each file as it is read, so the
  # subsequent find_shared_sites() intersects already-filtered samples.
  min_coverage <- config$min_coverage %||% 10L
  if (min_coverage > 0) {
    message(sprintf("Applying min_coverage = %d at load time", min_coverage))
  }

  # Load all data
  all_samples <- load_data(
    dir_path = config$data_dir,
    sample_sheet = config$sample_sheet,
    groups = config$wt_group_id,
    min_coverage = min_coverage
  )

  message(sprintf("Loaded %d WT samples", length(all_samples)))

  # Filter to standard chromosomes (autosomes + X/Y, with/without "chr").
  # Mitochondrial (M/MT) is excluded by default: SMFnorm's .chr_to_int() has no
  # mapping for it (NA-coercion warnings) and it is not wanted for DMR calling.
  if (config$standard_chr_only %||% TRUE) {
    pattern <- config$chr_pattern %||% "^(chr)?([0-9]{1,2}|X|Y)$"
    n_before <- nrow(all_samples[[1]])
    all_samples <- lapply(all_samples, function(dt) dt[grepl(pattern, chr)])
    message(sprintf("Standard-chromosome filter: %d -> %d rows in sample 1",
                    n_before, nrow(all_samples[[1]])))
  }

  # Find shared sites across WT replicates
  all_samples <- find_shared_sites(all_samples, filter = TRUE)

  # Verify alignment: downstream code (.pooled_rate, run_downsampled) assumes
  # all replicates share the same sites in the same row order.
  lens <- vapply(all_samples, nrow, integer(1))
  if (length(unique(lens)) != 1L) {
    stop(sprintf(
      "Replicates are not aligned after find_shared_sites (rows: %s). Check for non-standard contigs or duplicate sites.",
      paste(lens, collapse = ", ")))
  }

  message(sprintf("After shared-site filtering: %d sites per sample",
                  nrow(all_samples[[1]])))

  # Print summary
  # summarize_meth(all_samples)

  return(all_samples)
}


# Layer 1: Null simulation ------------------------------------------------

#' Validate requested scenario names against the available set.
#'
#' Without this, an empty/unknown `config$scenarios` selects zero scenarios, the
#' results table comes back column-less, and the downstream compile step fails
#' with a cryptic "object 'scenario' not found". This turns that into a clear,
#' actionable message naming the offending entries.
#' @noRd
.assert_known_scenarios <- function(requested, available) {
  if (length(requested) == 0L) {
    stop("config$scenarios is empty or NULL - no scenarios to run. ",
         "Set it to a subset of: ", paste(available, collapse = ", "),
         call. = FALSE)
  }
  bad <- setdiff(requested, available)
  if (length(bad)) {
    stop("Unknown scenario(s) in config$scenarios: ", paste(bad, collapse = ", "),
         ".\n  Available scenarios are: ", paste(available, collapse = ", "),
         ".\n  (If you expected these to exist, the running copy of ",
         "get_efficiency_scenarios() is out of date.)", call. = FALSE)
  }
}

#' Run the null simulation (false positive assessment)
#'
#' @param wt_reps Named list of WT replicate data.tables.
#' @param config Configuration list.
#' @return data.table of null simulation results (FP counts by scenario × method).
#' @export
run_null_simulation <- function(wt_reps, config) {
  message("\n", strrep("=", 60))
  message("LAYER 1: NULL SIMULATION (False Positive Assessment)")
  message(strrep("=", 60))

  scenarios <- get_efficiency_scenarios()
  .assert_known_scenarios(config$scenarios, names(scenarios))
  scenarios <- scenarios[config$scenarios]

  null_results <- list()
  # Per-scenario record of which methods could legitimately be applied. An
  # inapplicable method produces no rows in the FP table, and a bare gap there
  # reads as "scored zero". This makes the distinction explicit and auditable.
  applicability <- list()

  realized <- list()
  for (sc_name in names(scenarios)) {
    sc <- .realize_scenario(scenarios[[sc_name]], sc_name, length(wt_reps),
                            config$seed)
    message(sprintf("\n--- Scenario: %s ---", sc$label))
    if (!is.null(sc$random)) {
      message(sprintf("Random efficiencies  A: %s  (mean %.3f) | B: %s  (mean %.3f)",
                      paste(round(sc$efficiency_A, 3), collapse = ", "),
                      mean(sc$efficiency_A),
                      paste(round(sc$efficiency_B, 3), collapse = ", "),
                      mean(sc$efficiency_B)))
      realized[[sc_name]] <- data.table(
        scenario = sc_name, seed = config$seed,
        group = rep(c("A", "B"), each = length(wt_reps)),
        replicate = rep(seq_along(wt_reps), 2),
        efficiency = c(sc$efficiency_A, sc$efficiency_B))
    }

    # Broad-difference scenarios: genuine 1 Mb domains in group B. Calls
    # inside them are not false positives; they are scored as retention.
    broad <- NULL
    if (!is.null(sc$broad)) {
      domains <- .select_broad_domains(wt_reps[[1]], sc$broad$fraction,
                                       sc$broad$domain_bp, seed = config$seed + 6000)
      broad <- list(domains = domains, effect = sc$broad$effect,
                    windows = .domain_windows(wt_reps[[1]], domains))
      message(sprintf("Broad domains: %d x %.0f kb (%.0f%% of windows), effect +%.2f",
                      nrow(domains), sc$broad$domain_bp / 1000,
                      100 * sc$broad$fraction, sc$broad$effect))
    }

    # Create pseudo-groups with efficiency distortion (clone mode: 3 vs 3)
    pseudo <- create_pseudo_groups(
      replicates = wt_reps,
      efficiency_A = sc$efficiency_A,
      efficiency_B = sc$efficiency_B,
      mode = config$sim_mode %||% "clone",
      seed = config$seed,
      dispersion_s = config$dispersion_s,
      matched_means = isTRUE(sc$matched_means),
      noise = .noise_from_config(config),
      efficiency_model = config$efficiency_model %||% "multiplicative",
      broad = broad
    )

    # Run all normalization methods
    method_results <- run_all_methods(
      pseudo_groups = pseudo,
      methods = config$methods,
      SMFnorm_params = list(
        within_alpha = config$within_alpha,
        between_alpha = config$between_alpha,
        min_coverage = config$min_coverage %||% 10,
        rate_between_groups = config$rate_between_groups %||% TRUE,
        max_quantiles = config$max_quantiles %||% 50L
      )
    )

    applicability[[sc_name]] <- .applicability_rows(sc_name, config$methods,
                                                    method_results)

    # Call DMRs and classify for each method
    null_results[[sc_name]] <- list()

    for (m_name in names(method_results)) {
      m_res <- method_results[[m_name]]

      dmr_dir <- file.path(config$output_dir, "null", sc_name, m_name)

      dmrs <- tryCatch({
        call_dmrs_metilene(
          split_data = m_res$data,
          out_dir = dmr_dir,
          metilene_path = config$metilene_path,
          min_cpg = config$metilene_min_cpg,
          min_diff = config$metilene_min_diff,
          metilene_max_dist = config$metilene_max_dist,
          q_cutoff = config$metilene_qval %||% 0.05,
          q_source = config$metilene_q_source %||% "metilene",
          p_column = config$metilene_p_column %||% "2dks",
          min_effect = config$metilene_min_effect %||% 0,
          mtc = config$metilene_mtc %||% 1,
          keep_input = isTRUE(config$keep_metilene_input)
        )
      }, error = function(e) {
        # Stop, naming where it failed. Substituting an empty table here used
        # to score a failed DMR call as "0 false positives".
        stop(sprintf("DMR calling failed for %s/%s: %s",
                     sc_name, m_name, conditionMessage(e)), call. = FALSE)
      })

      # In null simulation, all DMRs are FP -- except, in a broad-difference
      # scenario, those inside the genuine domains.
      dom <- NULL
      if (!is.null(broad)) {
        dom <- .split_domain_calls(dmrs, broad$domains, broad$windows)
        dmrs <- dom$outside
      }
      res <- classify_dmrs(called_dmrs = dmrs, truth_regions = NULL)
      if (!is.null(dom)) {
        res$domain <- list(n_calls = dom$n_domain_calls, retained = dom$retained)
      }
      null_results[[sc_name]][[m_name]] <- res

      message(sprintf("  %s: %d false positive DMRs%s", m_name, nrow(dmrs),
                      if (is.null(dom)) "" else sprintf(
                        " | broad domains: %d calls, %.2f retained",
                        dom$n_domain_calls, dom$retained)))
    }
  }

  # The efficiencies drawn for random-efficiency scenarios, one row per sample.
  if (length(realized)) {
    dir.create(config$output_dir, recursive = TRUE, showWarnings = FALSE)
    fwrite(rbindlist(realized),
           file.path(config$output_dir, "random_efficiencies.csv"))
  }

  # Compile results
  .write_applicability(applicability, config$output_dir,
                      "null_method_applicability.csv")

  null_summary <- compile_null_results(null_results)
  out_path <- file.path(config$output_dir, "null_simulation_results.csv")
  fwrite(null_summary, out_path)
  message(sprintf("\nNull simulation results saved to: %s", out_path))

  return(null_summary)
}


# Layer 2: Spike-in simulation --------------------------------------------

#' Run the spike-in simulation (sensitivity assessment)
#'
#' @param wt_reps Named list of WT replicate data.tables.
#' @param config Configuration list.
#' @return data.table of spike-in results by scenario × effect_size × method.
#'   Its `"by_density"` attribute, also written to `spikein_by_density.csv`,
#'   holds region-level sensitivity per spike-in density stratum.
#'   `sensitivity` counts regions with a call (significant and at least
#'   `metilene_min_effect`); `sensitivity_significant` counts regions with a
#'   significant segment of any size. In parametric mode `spikein_regions.csv`
#'   also records each region's planted direction (see [spikein_direction()]).
#' @export
run_spikein_simulation <- function(wt_reps, config) {
  message("\n", strrep("=", 60))
  message("LAYER 2: SPIKE-IN SIMULATION (Sensitivity Assessment)")
  message(strrep("=", 60))
  
  scenarios <- get_efficiency_scenarios()
  .assert_known_scenarios(config$scenarios, names(scenarios))
  scenarios <- scenarios[config$scenarios]

  sim_mode <- config$sim_mode %||% "clone"
  message(sprintf("Spike-in construction mode: %s", sim_mode))

  # Select spike-in regions once (same regions for all scenarios)
  ref_dt <- wt_reps[[1]]
  spikein_density <- config$spikein_density %||% "stratified"
  if (identical(spikein_density, "stratified")) {
    spikein_regions <- select_stratified_spikein_regions(
      dt = ref_dt,
      n_regions = config$n_spikein_regions %||% 300,
      region_width_bp = config$region_width_bp %||% 2000,
      min_sites = config$min_sites %||% 10,
      max_median_spacing = config$max_median_spacing %||% 200,
      n_strata = config$spikein_density_strata %||% 3L,
      seed = config$seed + 1000
    )
  } else {
    spikein_regions <- select_dense_spikein_regions(
      dt = ref_dt,
      n_regions = config$n_spikein_regions %||% 300,
      region_width_bp = config$region_width_bp %||% 2000,
      min_sites = config$min_sites %||% 10,
      max_median_spacing = config$max_median_spacing %||% 200,
      seed = config$seed + 1000
    )
    spikein_regions[, density_stratum := "densest"]
  }

  # Fix data.table internal reference
  spikein_regions <- spikein_regions[]

  # Which group carries each region's effect. With "both" (default), half the
  # regions are assigned to each group at random. Putting every effect in group
  # B -- which in the bias scenarios is also the less efficient group, and
  # with "auto" direction every effect is an increase -- set the efficiency
  # artifact against the signal in every region, so raw data looked worse than
  # it would in a real experiment. Clone mode always uses group B.
  spikein_groups <- config$spikein_groups %||% "both"
  if (sim_mode == "parametric" && identical(spikein_groups, "both")) {
    set.seed(config$seed + 3000)
    spikein_regions[, target_group := sample(rep(c("A", "B"), length.out = .N))]
  } else {
    spikein_regions[, target_group := "B"]
  }
  message(sprintf("Spike-in effects carried by group A in %d regions, group B in %d",
                  sum(spikein_regions$target_group == "A"),
                  sum(spikein_regions$target_group == "B")))
  
  # The planted direction of each region (parametric mode; it depends only on
  # the baseline rate, so it is the same at every effect size). Without it a
  # detected region cannot be told from one where an efficiency bias produced
  # a call of the opposite sign.
  if (sim_mode == "parametric") {
    planted <- spikein_direction(ref_dt, .pooled_rate(wt_reps), spikein_regions)
    spikein_regions[, names(planted) := planted]
  }

  # Save regions for reference
  regions_path <- file.path(config$output_dir, "spikein_regions.csv")
  dir.create(dirname(regions_path), recursive = TRUE, showWarnings = FALSE)
  fwrite(spikein_regions, regions_path)
  
  all_results <- list()
  applicability <- list()   # see run_null_simulation()
  
  for (sc_name in names(scenarios)) {
    # Same draw as the null layer for a random-efficiency scenario.
    sc <- .realize_scenario(scenarios[[sc_name]], sc_name, length(wt_reps),
                            config$seed)
    message(sprintf("\n--- Scenario: %s ---", sc$label))

    # Broad-difference scenarios: genuine 1 Mb domains in group B, placed away
    # from the spike-in regions so local sensitivity is measured cleanly.
    broad <- NULL
    if (!is.null(sc$broad)) {
      if (sim_mode != "parametric") {
        stop("run_spikein_simulation: broad-difference scenario '", sc_name,
             "' needs sim_mode = 'parametric'.", call. = FALSE)
      }
      domains <- .select_broad_domains(wt_reps[[1]], sc$broad$fraction,
                                       sc$broad$domain_bp, exclude = spikein_regions,
                                       seed = config$seed + 6000)
      broad <- list(domains = domains, effect = sc$broad$effect,
                    windows = .domain_windows(wt_reps[[1]], domains))
      message(sprintf("Broad domains: %d x %.0f kb, effect +%.2f, avoiding spike-ins",
                      nrow(domains), sc$broad$domain_bp / 1000, sc$broad$effect))
    }

    for (effect in config$effect_sizes) {
      result_key <- paste(sc_name, effect, sep = "_effect")
      message(sprintf("\n  Effect size: %.2f", effect))
      
      n_reps <- length(wt_reps)
      rep_names <- names(wt_reps)
      
      # Resolve per-replicate efficiencies. Seed first so range-based scenarios
      # (which sample via runif) give the same efficiencies across effect sizes
      # and are reproducible across runs.
      set.seed(config$seed)
      eff_A <- .resolve_efficiencies(sc$efficiency_A, n_reps, "A")
      eff_B <- .resolve_efficiencies(sc$efficiency_B, n_reps, "B")

      # This layer builds `pseudo` by hand rather than via
      # create_pseudo_groups(), so repeat its matched-mean guard here. See that
      # function for why a declared matched-mean scenario must stay matched.
      eff_diff <- abs(mean(eff_A) - mean(eff_B))
      if (isTRUE(sc$matched_means) && eff_diff > 1e-8) {
        stop(sprintf(
          paste0("run_spikein_simulation: scenario '%s' declares ",
                 "matched_means = TRUE, but the realized efficiencies give a ",
                 "between-group mean difference of %.4f.\n",
                 "  A: %s  (mean %.4f)\n",
                 "  B: %s  (mean %.4f)\n",
                 "Rebalance the two vectors in get_efficiency_scenarios(), or ",
                 "supply explicit length-%d vectors for both groups."),
          sc_name, eff_diff,
          paste(round(eff_A, 4), collapse = ", "), mean(eff_A),
          paste(round(eff_B, 4), collapse = ", "), mean(eff_B),
          n_reps), call. = FALSE)
      }


      if (sim_mode == "parametric") {
        # Parametric: inject each region's effect into the pooled TRUE rate
        # of the group it is assigned to, then draw both groups independently
        # from their respective rates.
        pooled_p <- .pooled_rate(wt_reps)
        inj <- inject_spikein_parametric(
          ref_dt = wt_reps[[1]],
          p = pooled_p,
          regions = spikein_regions,
          effect_size = effect,
          direction = "auto",
          seed = config$seed + 2000,
          target_group = spikein_regions$target_group
        )
        if (!is.null(broad)) {
          inj$p_B <- .apply_broad_shift(wt_reps[[1]], inj$p_B, broad$domains,
                                        broad$effect)
        }
        noise <- .noise_from_config(config)

        distorted_A <- mapply(function(dt, eff, i) {
          .draw_parametric_rep(dt, inj$p_A, eff,
                               config$seed + 4000 + i, config$dispersion_s,
                               noise, config$efficiency_model %||% "multiplicative")
        }, wt_reps, eff_A, seq_along(wt_reps), SIMPLIFY = FALSE)
        names(distorted_A) <- paste0("PseudoA_", rep_names)

        distorted_B <- mapply(function(dt, eff, i) {
          .draw_parametric_rep(dt, inj$p_B, eff,
                               config$seed + 5000 + i, config$dispersion_s,
                               noise, config$efficiency_model %||% "multiplicative")
        }, wt_reps, eff_B, seq_along(wt_reps), SIMPLIFY = FALSE)
        names(distorted_B) <- paste0("PseudoB_", rep_names)

      } else {
        # Clone: inject spike-ins into realized group-B counts BEFORE efficiency,
        # then thin/resample both groups from the same source replicates.
        reps_B_injected <- lapply(seq_len(n_reps), function(i) {
          injection <- inject_spikein_dmrs(
            dt = wt_reps[[i]],
            regions = spikein_regions,
            effect_size = effect,
            direction = "auto",
            seed = config$seed + 2000 + i
          )
          injection$data
        })
        names(reps_B_injected) <- rep_names

        distorted_A <- mapply(function(dt, eff, i) {
          simulate_efficiency(dt, eff, seed = config$seed + 4000 + i,
                              dispersion_s = config$dispersion_s)
        }, wt_reps, eff_A, seq_along(wt_reps), SIMPLIFY = FALSE)
        names(distorted_A) <- paste0("PseudoA_", rep_names)

        distorted_B <- mapply(function(dt, eff, i) {
          simulate_efficiency(dt, eff, seed = config$seed + 5000 + i,
                              dispersion_s = config$dispersion_s)
        }, reps_B_injected, eff_B, seq_along(reps_B_injected), SIMPLIFY = FALSE)
        names(distorted_B) <- paste0("PseudoB_", rep_names)
      }
      
      pseudo <- list(
        PseudoA = distorted_A,
        PseudoB = distorted_B,
        params = list(
          efficiency_A = eff_A,
          efficiency_B = eff_B,
          effect_size = effect,
          dispersion_s = config$dispersion_s,
          sim_mode = sim_mode,
          n_spikein_regions = nrow(spikein_regions)
        )
      )
      
      # Step 3: Run all normalization methods
      method_results <- run_all_methods(
        pseudo_groups = pseudo,
        methods = config$methods,
        SMFnorm_params = list(
          within_alpha = config$within_alpha,
          between_alpha = config$between_alpha,
          min_coverage = config$min_coverage,
          rate_between_groups = config$rate_between_groups %||% TRUE,
          max_quantiles = config$max_quantiles %||% 50L
        )
      )
      
      applicability[[result_key]] <- .applicability_rows(
        result_key, config$methods, method_results)

      # Step 4: Call DMRs and evaluate
      all_results[[result_key]] <- list()
      
      for (m_name in names(method_results)) {
        m_res <- method_results[[m_name]]
        
        dmr_dir <- file.path(config$output_dir, "spikein", sc_name,
                             paste0("effect_", effect), m_name)
        
        dmrs <- tryCatch({
          call_dmrs_metilene(
            split_data = m_res$data,
            out_dir = dmr_dir,
            metilene_path = config$metilene_path,
            min_cpg = config$metilene_min_cpg,
            min_diff = config$metilene_min_diff,
            metilene_max_dist = config$metilene_max_dist,
            q_cutoff = config$metilene_qval %||% 0.05,
            q_source = config$metilene_q_source %||% "metilene",
            p_column = config$metilene_p_column %||% "2dks",
            min_effect = config$metilene_min_effect %||% 0,
            mtc = config$metilene_mtc %||% 1,
            keep_input = isTRUE(config$keep_metilene_input)
          )
        }, error = function(e) {
          # Stop, naming where it failed. Substituting an empty table here
          # used to score a failed DMR call as 0 sensitivity and 0 FP.
          stop(sprintf("DMR calling failed for %s/%s/effect%.2f: %s",
                       sc_name, m_name, effect, conditionMessage(e)),
               call. = FALSE)
        })
        
        # In broad-difference scenarios, calls inside the genuine domains are
        # neither spike-in hits nor false positives; score them separately.
        significant <- attr(dmrs, "significant")
        dom <- NULL
        if (!is.null(broad)) {
          dom <- .split_domain_calls(dmrs, broad$domains, broad$windows)
          dmrs <- dom$outside
        }
        eval_result <- classify_dmrs(
          called_dmrs = dmrs,
          truth_regions = spikein_regions
        )
        # Regions with a significant segment before the effect-size cut.
        if (!is.null(significant)) {
          eval_result$significant_regions <- classify_dmrs(
            called_dmrs = significant,
            truth_regions = spikein_regions
          )$detected_regions
          eval_result$summary["regions_significant"] <-
            length(eval_result$significant_regions)
        }
        if (!is.null(dom)) {
          eval_result$domain <- list(n_calls = dom$n_domain_calls,
                                     retained = dom$retained)
        }
        
        all_results[[result_key]][[m_name]] <- eval_result
        metrics <- compute_metrics(eval_result$summary)
        
        message(sprintf(
          "    %s: calls TP=%d FP=%d | regions det=%d/%d | sens=%.3f prec=%.3f F1=%.3f",
          m_name, metrics$TP, metrics$FP,
          metrics$regions_detected, metrics$n_regions,
          metrics$sensitivity, metrics$precision, metrics$F1))
      }
    }
  }
  
  # Compile results
  .write_applicability(applicability, config$output_dir,
                      "spikein_method_applicability.csv")

  spikein_summary <- compile_results(all_results)
  
  # Parse scenario and effect size from the result key
  spikein_summary[, c("efficiency_scenario", "effect_info") :=
                    tstrsplit(scenario, "_effect", fixed = TRUE)]
  spikein_summary[, effect_size := as.numeric(effect_info)]
  spikein_summary[, effect_info := NULL]
  
  out_path <- file.path(config$output_dir, "spikein_simulation_results.csv")
  fwrite(spikein_summary, out_path)
  message(sprintf("\nSpike-in simulation results saved to: %s", out_path))

  # Sensitivity by density stratum of the spike-in regions
  by_density <- compile_density_results(all_results, spikein_regions)
  if (nrow(by_density)) {
    by_density[, c("efficiency_scenario", "effect_info") :=
                 tstrsplit(scenario, "_effect", fixed = TRUE)]
    by_density[, effect_size := as.numeric(effect_info)]
    by_density[, effect_info := NULL]
    fwrite(by_density, file.path(config$output_dir, "spikein_by_density.csv"))
  }
  attr(spikein_summary, "by_density") <- by_density
  
  return(spikein_summary)
}

# Null-coalescing operator
`%||%` <- function(x, y) if (is.null(x)) y else x # now in R >= 4.4


# Main entry point --------------------------------------------------------

#' Run the full simulation benchmark
#' 
#' @export 
main <- function() {
  config <- parse_args()

  message("Simulation Configuration:")
  message(sprintf("  Data directory:   %s", config$data_dir))
  message(sprintf("  Sample sheet:     %s", config$sample_sheet))
  message(sprintf("  Output directory: %s", config$output_dir))
  message(sprintf("  WT group:         %s", config$wt_group_id))
  message(sprintf("  Scenarios:        %s", paste(config$scenarios, collapse = ", ")))
  message(sprintf("  Methods:          %s", paste(config$methods, collapse = ", ")))
  message(sprintf("  Effect sizes:     %s", paste(config$effect_sizes, collapse = ", ")))
  message(sprintf("  Seed:             %d", config$seed))

  # Create output directory
  dir.create(config$output_dir, recursive = TRUE, showWarnings = FALSE)

  # Save config for reproducibility
  saveRDS(config, file.path(config$output_dir, "config.rds"))

  # Load data
  wt_reps <- prepare_wt_replicates(config)

  # Run simulations
  null_results   <- run_null_simulation(wt_reps, config)
  spikein_results <- run_spikein_simulation(wt_reps, config)

  # Save combined results
  saveRDS(list(
    null = null_results,
    spikein = spikein_results,
    config = config
  ), file.path(config$output_dir, "all_results.rds"))

  message("\n", strrep("=", 60))
  message("SIMULATION COMPLETE")
  message(strrep("=", 60))

  message("\nNull simulation summary:")
  print(null_results)

  message("\nSpike-in simulation summary:")
  print(spikein_results)
}
