#!/usr/bin/env Rscript

# 01_simulate_efficiency.R
# Core simulation functions for enzyme efficiency distortion and DMR spike-ins
#
# Efficiency scenarios model WITHIN-GROUP replicate-to-replicate variation,
# reflecting real experimental conditions where replicates are processed on
# different days with varying enzyme efficiencies. Both groups span similar
# efficiency ranges with no systematic between-group bias.

# Enzyme efficiency simulation --------------------------------------------

#' Draw counts from a Beta-binomial (or Binomial) at a given mean rate
#'
#' For each element, draws `Binomial(size, p)` where `p = mean_rate` when `s` is
#' `NULL`/`Inf`, or `p ~ Beta(mean_rate * s, (1 - mean_rate) * s)` when `s` is
#' finite (overdispersion, precision `s = alpha + beta`). Boundary means (0 or 1)
#' carry no dispersion and use `p = mean_rate` directly.
#'
#' @param mean_rate Numeric vector of target mean methylation rates.
#' @param size Numeric vector of coverages (recycled/aligned to `mean_rate`).
#' @param s Optional Beta precision; `NULL`/`Inf` gives a plain Binomial.
#' @return Integer vector of methylated counts.
#' @keywords internal
.betabinom_counts <- function(mean_rate, size, s = NULL) {
  mean_rate <- pmin(1, pmax(0, mean_rate))
  p <- mean_rate
  if (!is.null(s) && is.finite(s)) {
    mid <- mean_rate > 0 & mean_rate < 1
    p[mid] <- rbeta(sum(mid), mean_rate[mid] * s, (1 - mean_rate[mid]) * s)
  }
  rbinom(length(p), size = pmax(0L, as.integer(round(size))), prob = p)
}


#' Pooled per-site true methylation rate across replicates
#'
#' Coverage-weighted: `p = sum(mc) / sum(cov)` over the replicate list. Used as
#' the ground-truth rate for parametric pseudo-group construction.
#'
#' @param replicates List of aligned replicate data.tables (need `mc`, `cov`).
#' @return Numeric vector of pooled rates (0 where total coverage is 0).
#' @keywords internal
.pooled_rate <- function(replicates) {
  tot_mc  <- Reduce(`+`, lapply(replicates, function(dt) as.numeric(dt$mc)))
  tot_cov <- Reduce(`+`, lapply(replicates, function(dt) as.numeric(dt$cov)))
  ifelse(tot_cov > 0, tot_mc / tot_cov, 0)
}


#' Logit shift equivalent to a labeling efficiency
#'
#' Solves for the shift \eqn{\delta} such that
#' \code{mean(plogis(qlogis(p) + delta))} equals \code{efficiency * mean(p)}:
#' the same genome-wide loss of signal as the multiplicative model, but spread
#' across rate levels the way real efficiency differences are. Uses an evenly
#' spaced subsample of sites (deterministic; does not touch the RNG).
#'
#' @param p True-rate vector.
#' @param efficiency Scalar in (0, 1].
#' @param n_sample Number of sites used to solve for the shift.
#' @return The shift \eqn{\delta} (<= 0).
#' @keywords internal
.efficiency_shift <- function(p, efficiency, n_sample = 2e5) {
  if (efficiency >= 1) return(0)
  idx <- unique(round(seq(1, length(p), length.out = min(n_sample, length(p)))))
  q <- p[idx]
  inside <- q > 0 & q < 1
  lq <- stats::qlogis(q[inside])
  edge <- sum(q[!inside])
  target <- efficiency * mean(q)
  f <- function(d) (sum(stats::plogis(lq + d)) + edge) / length(q) - target
  if (f(-30) > 0) {
    stop(".efficiency_shift: efficiency ", efficiency, " cannot be reached by a ",
         "logit shift (too many sites at rate 1).", call. = FALSE)
  }
  stats::uniroot(f, c(-30, 0), tol = 1e-8)$root
}


#' Apply labeling efficiency to true rates
#'
#' \describe{
#'   \item{"multiplicative"}{\code{rate * efficiency}: every site loses the
#'     same fraction. The original SMFsim model, and exactly the shape a
#'     per-rate-bin correction undoes.}
#'   \item{"logit"}{\code{plogis(qlogis(rate) + delta)}, with \code{delta}
#'     from [.efficiency_shift()] so the genome-wide mean loss matches
#'     \code{efficiency}. Compresses the loss near rates of 0 and 1.}
#' }
#'
#' Evidence (diagnose_efficiency_shape.R, M-series chr1, 2026-10-28): across
#' rate deciles 4-10, a constant ratio (multiplicative) fits 6 of 7 replicate
#' pairs with a real efficiency difference better than a constant logit shift.
#' The exception is the most extreme pair, M1 N3 vs N2 (logit difference
#' 0.68-0.70 across those deciles while the ratio drifts 1.4 -> 1.8 -> 1.4);
#' N3 also mixes sequencing runs differently from the other M1 libraries. For
#' moderate efficiency differences the two shapes are close at the low rates
#' where most GpC sites lie. "multiplicative" is the default; "logit" is an
#' alternative shape for robustness checks. In both, the matched-mean logit
#' shift agrees with the observed one (e.g. 0.72 vs 0.69, 0.41 vs 0.41).
#'
#' @param rate True-rate vector.
#' @param efficiency Scalar in (0, 1].
#' @param model "multiplicative" or "logit".
#' @return Expected observed-rate vector.
#' @keywords internal
.apply_efficiency <- function(rate, efficiency, model = "multiplicative") {
  if (identical(model, "multiplicative")) return(rate * efficiency)
  if (!identical(model, "logit")) {
    stop(".apply_efficiency: unknown efficiency model '", model, "'.", call. = FALSE)
  }
  out <- rate
  d <- .efficiency_shift(rate, efficiency)
  if (d == 0) return(out)
  inside <- rate > 0 & rate < 1
  out[inside] <- stats::plogis(stats::qlogis(rate[inside]) + d)
  out
}


#' Group sites into consecutive genomic blocks of a fixed width
#'
#' @param chr,pos Site coordinates (sorted within chromosome).
#' @param bp Block width in base pairs.
#' @return Integer block id per site, 1..n_blocks.
#' @keywords internal
.site_blocks <- function(chr, pos, bp) {
  data.table::rleid(chr, as.integer(pos) %/% as.integer(bp))
}


#' Replicate-noise settings from a config list
#'
#' Collects the structured-noise settings used by [.draw_parametric_rep()].
#' Returns `NULL` when both components are off, which makes the draw take its
#' original site-independent path exactly.
#'
#' @param config Configuration list from [parse_args()].
#' @return `NULL` or a list with `fragment_bp`, `fragment_rho`,
#'   `bio_region_bp`, `bio_region_sd`.
#' @keywords internal
.noise_from_config <- function(config) {
  noise <- list(
    fragment_bp   = config$fragment_bp   %||% 50L,
    fragment_rho  = config$fragment_rho  %||% 0,
    bio_region_bp = config$bio_region_bp %||% 1000L,
    bio_region_sd = config$bio_region_sd %||% 0
  )
  if (noise$fragment_rho <= 0 && noise$bio_region_sd <= 0) return(NULL)
  noise
}


#' Draw one parametric replicate from a per-site true rate
#'
#' Reuses the template's real coordinates and coverage, but regenerates `mc`
#' from scratch as `BetaBinom(cov, p * efficiency, dispersion_s)`. Seeded
#' independently so replicates and groups share no realized noise.
#'
#' Two optional, structured noise components (`noise`, see
#' [.noise_from_config()]) make replicates behave like real ones:
#' \describe{
#'   \item{Shared-fragment noise (`fragment_rho`, `fragment_bp`)}{Sites read
#'     on the same sequenced molecules share their sampling noise: in real M1
#'     data, replicate residuals of neighbouring GpC sites correlate at ~0.34
#'     within 50 bp and ~0 beyond. The binomial read-sampling draw is made
#'     through a Gaussian copula whose normal is shared, with weight
#'     `fragment_rho`, by all sites in the same `fragment_bp` block. Each
#'     count stays exactly `Binomial(cov, latent rate)` given its latent rate,
#'     so the dispersion calibration is unchanged. (Sharing the Beta latent
#'     instead cannot reach the observed correlation when overdispersion is
#'     low: the correlation comes from shared reads, not shared rates.)}
#'   \item{Region-level biological variation (`bio_region_sd`,
#'     `bio_region_bp`)}{Each replicate gets its own shift of the TRUE rate,
#'     normal on the logit scale with SD `bio_region_sd`, shared by all sites
#'     in a `bio_region_bp` block, applied before efficiency. This is the
#'     between-individual variation of tissue or patient samples. The M1 cell
#'     line shows none (residual correlation ~0 beyond 150 bp), so it is off
#'     by default and used as a stress test: shrinkage-type normalization looks
#'     harmless without it.}
#' }
#'
#' @param template Source data.table supplying coordinates and `cov`.
#' @param p Per-site true rate vector (e.g. from [.pooled_rate()]).
#' @param efficiency Scalar enzyme efficiency in (0, 1].
#' @param seed_i Integer seed for this replicate.
#' @param dispersion_s Optional Beta precision (`NULL`/`Inf` = binomial).
#' @param noise `NULL` (site-independent noise, the original behaviour) or a
#'   list from [.noise_from_config()].
#' @param efficiency_model How efficiency acts on the true rate:
#'   "multiplicative" (default here, the original behaviour) or "logit"; see
#'   [.apply_efficiency()].
#' @return data.table copy of `template` with regenerated `mc` and `rate`.
#' @keywords internal
.draw_parametric_rep <- function(template, p, efficiency, seed_i,
                                 dispersion_s = NULL, noise = NULL,
                                 efficiency_model = "multiplicative") {
  set.seed(seed_i)
  out <- copy(template)

  if (is.null(noise)) {
    mc_new <- .betabinom_counts(.apply_efficiency(p, efficiency, efficiency_model),
                                out$cov, dispersion_s)
  } else {
    n <- length(p)
    rate <- p

    # Region-level biological variation: shift the true rate on the logit
    # scale, per replicate, before efficiency.
    if (noise$bio_region_sd > 0) {
      blk <- .site_blocks(out$chr, out$pos, noise$bio_region_bp)
      shift <- stats::rnorm(max(blk), 0, noise$bio_region_sd)[blk]
      inside <- rate > 0 & rate < 1
      rate[inside] <- stats::plogis(stats::qlogis(rate[inside]) + shift[inside])
    }

    mu <- pmin(1, pmax(0, .apply_efficiency(rate, efficiency, efficiency_model)))
    rho <- noise$fragment_rho

    if (rho > 0) {
      # Per-site latent rate: independent Beta overdispersion, as before.
      lat <- mu
      if (!is.null(dispersion_s) && is.finite(dispersion_s)) {
        mid <- mu > 0 & mu < 1
        lat[mid] <- stats::rbeta(sum(mid), mu[mid] * dispersion_s,
                                 (1 - mu[mid]) * dispersion_s)
      }
      # Read sampling through a Gaussian copula: sites in the same fragment
      # block share part of the normal behind their binomial draw, as sites
      # read on the same molecules do. Each count stays exactly
      # Binomial(cov, latent rate) given its latent rate.
      fb <- .site_blocks(out$chr, out$pos, noise$fragment_bp)
      z <- sqrt(rho) * stats::rnorm(max(fb))[fb] +
        sqrt(1 - rho) * stats::rnorm(n)
      mc_new <- stats::qbinom(stats::pnorm(z),
                              size = pmax(0L, as.integer(round(out$cov))),
                              prob = lat)
    } else {
      mc_new <- .betabinom_counts(mu, out$cov, dispersion_s)
    }
  }

  set(out, j = "mc", value = mc_new)
  set(out, j = "rate", value = ifelse(out$cov > 0, mc_new / out$cov, 0))
  out
}


#' Simulate enzyme efficiency distortion on a single sample
#'
#' For each site, resample methylated counts to reflect a simulated enzyme
#' efficiency. Two noise models are supported:
#' \describe{
#'   \item{Binomial (default)}{`new_mc ~ Binomial(original_mc, efficiency)`.
#'     This is the minimum-variance model and reproduces the original behavior
#'     exactly. Note `Binomial(mc, eff)` has the same marginal as
#'     `Binomial(cov, rate * eff)`, the form the beta-binomial path generalizes.}
#'   \item{Beta-binomial (`dispersion_s` finite)}{Draws a latent per-site rate
#'     `p ~ Beta(mu * s, (1 - mu) * s)` with `mu = rate * efficiency` and
#'     `s = dispersion_s`, then `new_mc ~ Binomial(cov, p)`. This injects
#'     overdispersion calibrated to real replicate variability (smaller `s` =
#'     more dispersion; `s = Inf` reduces to the Binomial path).}
#' }
#' Coverage stays constant in both cases (efficiency affects methylation
#' labeling, not sequencing depth).
#'
#' @param dt data.table with columns: chr, pos, strand, site, mc, cov, rate
#' @param efficiency Numeric scalar in (0, 1]. The simulated enzyme efficiency.
#'   Values < 1 reduce observed methylation proportional to accessibility.
#' @param seed Optional integer seed for reproducibility.
#' @param dispersion_s Optional Beta precision (`alpha + beta`) for beta-binomial
#'   overdispersion. `NULL` or `Inf` (default) uses the original pure-binomial
#'   model. Calibrate with `inst/scripts/calibrate_replicate_noise.R` on
#'   replicates that are separate labeling reactions (128 for the M-series
#'   M1 replicates).
#' @return data.table with distorted mc and recalculated rate (cov unchanged).
simulate_efficiency <- function(dt, efficiency, seed = NULL, dispersion_s = NULL) {
  stopifnot(
    is.data.table(dt),
    all(c("mc", "cov", "rate") %in% names(dt)),
    is.numeric(efficiency), length(efficiency) == 1,
    efficiency > 0, efficiency <= 1
  )

  if (!is.null(seed)) set.seed(seed)

  out <- copy(dt)
  n <- nrow(out)

  if (is.null(dispersion_s) || !is.finite(dispersion_s)) {
    # Binomial resampling: each methylated read retained with prob = efficiency
    mc_new <- rbinom(n,
                     size = pmax(0L, as.integer(round(out$mc))),
                     prob = efficiency)
  } else {
    stopifnot(is.numeric(dispersion_s), length(dispersion_s) == 1,
              dispersion_s > 0)
    # Beta-binomial resample at mean rate mu = rate * efficiency, precision s.
    mc_new <- .betabinom_counts(out$rate * efficiency, out$cov, dispersion_s)
  }

  set(out, j = "mc", value = mc_new)
  set(out, j = "rate", value = ifelse(out$cov > 0, out$mc / out$cov, 0))

  return(out)
}


# Pseudo-group construction -----------------------------------------------

#' Resolve efficiency input to a per-replicate vector
#'
#' Handles explicit per-replicate vectors and min/max ranges (uniform
#' sampling). An explicit vector whose length does not match `n_reps` is
#' recycled to `n_reps` (e.g. a length-3 scenario applied to a 4-replicate
#' group) and then re-centred on the authored mean. A length-2 input is
#' always treated as a range unless `n_reps == 2`.
#'
#' The re-centring is not cosmetic. `rep_len()` duplicates the FIRST elements
#' of the vector, which shifts the group mean by an amount that depends on
#' which values happen to be listed first. In the within-group scenarios --
#' whose defining property is that the two groups have MATCHED means and
#' therefore contain no between-group artifact -- that silently injected a
#' between-group efficiency difference. On the 4-replicate M-series, `severe`
#' acquired a 0.075 difference with the sign REVERSED relative to the authored
#' design, which is the artifact the "true null" calibration was then measuring.
#' Re-centring makes the realized mean equal the authored mean for any
#' `n_reps`, so a matched-mean scenario stays matched.
#'
#' @param eff Numeric vector: length n_reps (explicit), length 2 (range), or any
#'   other length (recycled to n_reps and re-centred).
#' @param n_reps Number of replicates.
#' @param label Group label for messages.
#' @return Numeric vector of length n_reps.
#' @keywords internal
.resolve_efficiencies <- function(eff, n_reps, label) {
  stopifnot(is.numeric(eff), all(eff > 0), all(eff <= 1))

  if (length(eff) == n_reps) {
    # Explicit per-replicate values
    return(eff)
  } else if (length(eff) == 2) {
    # Range: sample uniformly
    message(sprintf("Group %s: sampling %d efficiencies from [%.2f, %.2f]",
                    label, n_reps, eff[1], eff[2]))
    return(runif(n_reps, min = eff[1], max = eff[2]))
  } else {
    # Recycle an explicit vector to the actual replicate count, then restore
    # the authored mean (see the note in the description).
    target_mean <- mean(eff)
    out <- rep_len(eff, n_reps)
    out <- out - mean(out) + target_mean

    clamped <- pmin(pmax(out, 0.01), 1)
    if (!isTRUE(all.equal(clamped, out))) {
      warning(sprintf(
        paste0("Group %s: re-centring %d efficiencies onto %d replicates ",
               "pushed values outside (0, 1]; they were clamped and the ",
               "realized mean (%.4f) no longer equals the authored mean ",
               "(%.4f). Supply an explicit length-%d vector instead."),
        label, length(eff), n_reps, mean(clamped), target_mean, n_reps),
        call. = FALSE)
      out <- clamped
    }

    message(sprintf(
      paste0("Group %s: recycling %d explicit efficiencies to %d replicates ",
             "(re-centred on authored mean %.4f)"),
      label, length(eff), n_reps, target_mean))
    return(out)
  }
}


#' Create pseudo-groups with per-replicate enzyme efficiency variation
#'
#' Takes a list of replicate data.tables and creates two pseudo-groups by
#' applying replicate-specific efficiency values. This models real experimental
#' conditions where individual replicates are processed on different days or
#' batches and have different enzyme efficiencies.
#'
#' Three modes are supported:
#' \describe{
#'   \item{mode = "clone"}{(Default) All replicates are used for BOTH groups.
#'     Each replicate is copied and distorted independently for group A and B,
#'     yielding a balanced N vs N design. NOTE: because both groups derive from
#'     the same realized replicates, the shared biological signal cancels in the
#'     between-group contrast, making the null artificially tight. Prefer
#'     "parametric" for a correctly-calibrated null.}
#'   \item{mode = "split"}{Replicates are split in half: first half goes to
#'     group A, second half to group B. Requires ≥4 replicates for balanced design.}
#'   \item{mode = "parametric"}{Each replicate is drawn INDEPENDENTLY (per group)
#'     from a per-site pooled true rate `p = sum(mc)/sum(cov)`, reusing the real
#'     per-site coverage. The two groups share no realized noise, so between-group
#'     variance is generated rather than cancelled, and a single `dispersion_s`
#'     calibrates both the within-group spread and the between-group contrast.
#'     N vs N design (N = number of source replicates).}
#' }
#'
#' @section Parametric sampling:
#' In "parametric" mode each pseudo-replicate is generated from a known per-site
#' ground truth rather than by re-using realized counts, in three layers:
#' \enumerate{
#'   \item True rate. A coverage-weighted pooled rate per site,
#'     `p_i = sum_r(mc_ir) / sum_r(cov_ir)` (`.pooled_rate()`), collapses the
#'     source replicates to one rate so all replicate variation can be
#'     regenerated and calibrated rather than inherited.
#'   \item Per-replicate draw (`.draw_parametric_rep()`, via
#'     `.betabinom_counts()`), reusing that replicate's REAL per-site coverage
#'     `cov_ij`: efficiency sets the target mean `mu_ij = p_i * e_j`; a latent
#'     rate is drawn `lambda_ij ~ Beta(mu_ij * s, (1 - mu_ij) * s)` (precision
#'     `s = dispersion_s`, giving `Var = mu(1-mu)/(s+1)`; `s = Inf` reduces to
#'     pure binomial); then `mc_ij ~ Binomial(cov_ij, lambda_ij)`.
#'   \item Independence. Every replicate is seeded independently (group A:
#'     `seed + i`, group B: `seed + 1000 + i`). Under the null both groups are
#'     drawn from the same `p_i`, so the between-group difference comes only from
#'     independent sampling and efficiency, with no shared realized noise to
#'     cancel (the failure of clone mode).
#' }
#' Coverage is preserved, not redrawn: each pseudo-replicate inherits its source
#' replicate's per-site coverage (total depth unchanged) and only the methylated
#' counts are drawn. For the spike-in layer the effect is injected into the true
#' rate `p_i` for group B before this draw (see `inject_spikein_parametric()`),
#' so it is a genuine biological difference that precedes efficiency and sampling.
#'
#' @param replicates Named list of data.tables (≥2 replicates).
#' @param efficiency_A Numeric vector: per-replicate efficiencies for group A.
#'   Can be length n_reps (explicit per-replicate) or length 2 (min/max range).
#' @param efficiency_B Same as efficiency_A but for group B.
#' @param mode Character: "clone" (default), "split", or "parametric".
#' @param seed Base seed for reproducibility.
#' @param dispersion_s Optional Beta precision for beta-binomial overdispersion,
#'   passed to [simulate_efficiency()]. `NULL`/`Inf` (default) = pure binomial.
#'   In "parametric" mode this is the primary noise knob (e.g. ~26 for M-series).
#' @param noise Structured replicate noise for "parametric" mode: `NULL`
#'   (site-independent, the original behaviour) or a list from
#'   [.noise_from_config()]. Ignored in "clone" and "split" modes.
#' @param broad Optional list `(domains, effect)`: raise group B's TRUE rate
#'   by `effect` inside `domains` (from [.select_broad_domains()]), a genuine
#'   broad difference. "parametric" mode only.
#' @param efficiency_model "multiplicative" or "logit" (see
#'   [.apply_efficiency()]); "parametric" mode only. Clone mode thins counts
#'   binomially, which is inherently multiplicative.
#' @param matched_means Logical. Declare that this scenario is designed to have
#'   EQUAL group mean efficiencies, i.e. it contains no between-group artifact
#'   and every call against it is a false positive. When `TRUE`, a realized
#'   between-group mean difference above 1e-8 is an error rather than a
#'   warning: a matched-mean scenario that has drifted is no longer a true
#'   null, and false positives measured against it partly reflect the drift
#'   instead of the method. Set from the scenario definition's
#'   `matched_means` field (see [get_efficiency_scenarios()]), not inferred
#'   from the values.
#' @return List with elements:
#'   \item{PseudoA}{Named list of distorted data.tables}
#'   \item{PseudoB}{Named list of distorted data.tables}
#'   \item{params}{List recording simulation parameters}
create_pseudo_groups <- function(replicates,
                                 efficiency_A = c(0.95, 0.70, 0.85),
                                 efficiency_B = c(0.90, 0.65, 0.80),
                                 mode = c("clone", "split", "parametric"),
                                 seed = 42,
                                 dispersion_s = NULL,
                                 matched_means = FALSE,
                                 noise = NULL,
                                 efficiency_model = "multiplicative",
                                 broad = NULL) {
  mode <- match.arg(mode)
  if (!is.null(broad) && mode != "parametric") {
    stop("create_pseudo_groups: broad-difference scenarios need mode = ",
         "'parametric'.", call. = FALSE)
  }
  stopifnot(is.list(replicates), length(replicates) >= 2)
  
  n_reps <- length(replicates)
  rep_names <- names(replicates)
  if (is.null(rep_names)) rep_names <- paste0("Rep", seq_len(n_reps))
  
  set.seed(seed)
  
  if (mode == "clone") {
    # Clone mode: all reps used for both groups (N vs N)
    eff_vals_A <- .resolve_efficiencies(efficiency_A, n_reps, "A")
    eff_vals_B <- .resolve_efficiencies(efficiency_B, n_reps, "B")
    
    message(sprintf("Clone mode: %d reps → %d vs %d design", n_reps, n_reps, n_reps))
    message(sprintf("PseudoA efficiencies: %s",
                    paste(round(eff_vals_A, 3), collapse = ", ")))
    message(sprintf("PseudoB efficiencies: %s",
                    paste(round(eff_vals_B, 3), collapse = ", ")))
    message(sprintf("PseudoA efficiency range: %.3f (sd=%.3f)",
                    diff(range(eff_vals_A)), sd(eff_vals_A)))
    message(sprintf("PseudoB efficiency range: %.3f (sd=%.3f)",
                    diff(range(eff_vals_B)), sd(eff_vals_B)))
    message(sprintf("Between-group mean difference: %.3f",
                    abs(mean(eff_vals_A) - mean(eff_vals_B))))
    
    pseudo_A <- mapply(function(dt, eff, i) {
      simulate_efficiency(dt, eff, seed = seed + i, dispersion_s = dispersion_s)
    }, replicates, eff_vals_A, seq_along(replicates), SIMPLIFY = FALSE)
    names(pseudo_A) <- paste0("PseudoA_", rep_names)

    pseudo_B <- mapply(function(dt, eff, i) {
      simulate_efficiency(dt, eff, seed = seed + 1000 + i,
                          dispersion_s = dispersion_s)
    }, replicates, eff_vals_B, seq_along(replicates), SIMPLIFY = FALSE)
    names(pseudo_B) <- paste0("PseudoB_", rep_names)

    params <- list(
      mode = "clone",
      n_source_reps = n_reps,
      n_reps_A = n_reps, n_reps_B = n_reps,
      efficiency_A = eff_vals_A,
      efficiency_B = eff_vals_B,
      mean_eff_A = mean(eff_vals_A),
      mean_eff_B = mean(eff_vals_B),
      sd_eff_A = sd(eff_vals_A),
      sd_eff_B = sd(eff_vals_B),
      dispersion_s = dispersion_s,
      seed = seed
    )
    
  } else if (mode == "split") {
    # Split mode: reps divided between groups
    n_A <- ceiling(n_reps / 2)
    n_B <- n_reps - n_A
    
    if (n_B < 2) {
      warning(sprintf(
        "Split mode with %d reps gives %d vs %d — consider mode = 'clone' for better power.",
        n_reps, n_A, n_B
      ))
    }
    
    idx_A <- seq_len(n_A)
    idx_B <- seq(n_A + 1, n_reps)
    
    eff_vals_A <- .resolve_efficiencies(efficiency_A, n_A, "A")
    eff_vals_B <- .resolve_efficiencies(efficiency_B, n_B, "B")
    
    message(sprintf("Split mode: %d reps → %d vs %d design", n_reps, n_A, n_B))
    message(sprintf("PseudoA efficiencies: %s",
                    paste(round(eff_vals_A, 3), collapse = ", ")))
    message(sprintf("PseudoB efficiencies: %s",
                    paste(round(eff_vals_B, 3), collapse = ", ")))
    
    pseudo_A <- mapply(function(dt, eff, i) {
      simulate_efficiency(dt, eff, seed = seed + i, dispersion_s = dispersion_s)
    }, replicates[idx_A], eff_vals_A, seq_along(idx_A), SIMPLIFY = FALSE)
    names(pseudo_A) <- paste0("PseudoA_", rep_names[idx_A])

    pseudo_B <- mapply(function(dt, eff, i) {
      simulate_efficiency(dt, eff, seed = seed + 1000 + i,
                          dispersion_s = dispersion_s)
    }, replicates[idx_B], eff_vals_B, seq_along(idx_B), SIMPLIFY = FALSE)
    names(pseudo_B) <- paste0("PseudoB_", rep_names[idx_B])
    
    params <- list(
      mode = "split",
      n_source_reps = n_reps,
      n_reps_A = n_A, n_reps_B = n_B,
      efficiency_A = eff_vals_A,
      efficiency_B = eff_vals_B,
      seed = seed
    )

  } else {
    # Parametric mode: draw each replicate INDEPENDENTLY (per group) from a
    # per-site pooled true rate. The two groups share no realized noise, so the
    # between-group contrast is generated rather than cancelled (unlike clone),
    # and one dispersion_s calibrates both within- and between-group variance.
    eff_vals_A <- .resolve_efficiencies(efficiency_A, n_reps, "A")
    eff_vals_B <- .resolve_efficiencies(efficiency_B, n_reps, "B")

    pooled_p <- .pooled_rate(replicates)
    # Group B's true rate: the same, plus any genuine broad difference.
    pooled_p_B <- if (is.null(broad)) pooled_p else
      .apply_broad_shift(replicates[[1]], pooled_p, broad$domains, broad$effect)

    message(sprintf("Parametric mode: %d reps → %d vs %d design (pooled p, s=%s)",
                    n_reps, n_reps, n_reps,
                    if (is.null(dispersion_s)) "Inf" else
                      format(dispersion_s)))
    message(sprintf("PseudoA efficiencies: %s",
                    paste(round(eff_vals_A, 3), collapse = ", ")))
    message(sprintf("PseudoB efficiencies: %s",
                    paste(round(eff_vals_B, 3), collapse = ", ")))
    realized_diff <- abs(mean(eff_vals_A) - mean(eff_vals_B))
    message(sprintf("Between-group mean efficiency difference: %.4f",
                    realized_diff))

    # A scenario that DECLARES matched_means = TRUE must realize matched means.
    # The declaration comes from the scenario definition, not from inspecting
    # the numbers: inferring intent from the values would disable the check in
    # exactly the case that needs it -- someone editing one group's vector and
    # breaking the match. Two ways it can break: an explicit vector recycled to
    # a different replicate count, or an edit to one group only. Either silently
    # turns a "true null" into a scenario containing a real between-group
    # artifact, and every method's false positives then partly measure that
    # artifact rather than the method.
    if (isTRUE(matched_means) && realized_diff > 1e-8) {
        stop(sprintf(
            paste0("create_pseudo_groups: this scenario declares ",
                   "matched_means = TRUE, but the realized per-replicate ",
                   "efficiencies give a between-group mean difference of ",
                   "%.4f.\n",
                   "  A: %s  (mean %.4f; authored mean %.4f)\n",
                   "  B: %s  (mean %.4f; authored mean %.4f)\n",
                   "A matched-mean scenario must stay matched, or its false ",
                   "positives are not false. Rebalance the two vectors, or ",
                   "supply explicit length-%d vectors for both groups."),
            realized_diff,
            paste(round(eff_vals_A, 4), collapse = ", "), mean(eff_vals_A),
            mean(efficiency_A),
            paste(round(eff_vals_B, 4), collapse = ", "), mean(eff_vals_B),
            mean(efficiency_B),
            n_reps), call. = FALSE)
    }

    # Both groups drawn independently from the SAME pooled true rate (null
    # biology); independent seeds mean no shared noise to cancel.
    pseudo_A <- mapply(function(dt, eff, i) {
      .draw_parametric_rep(dt, pooled_p, eff, seed + i, dispersion_s, noise,
                           efficiency_model)
    }, replicates, eff_vals_A, seq_along(replicates), SIMPLIFY = FALSE)
    names(pseudo_A) <- paste0("PseudoA_", rep_names)

    pseudo_B <- mapply(function(dt, eff, i) {
      .draw_parametric_rep(dt, pooled_p_B, eff, seed + 1000 + i, dispersion_s, noise,
                           efficiency_model)
    }, replicates, eff_vals_B, seq_along(replicates), SIMPLIFY = FALSE)
    names(pseudo_B) <- paste0("PseudoB_", rep_names)

    params <- list(
      mode = "parametric",
      n_source_reps = n_reps,
      n_reps_A = n_reps, n_reps_B = n_reps,
      efficiency_A = eff_vals_A,
      efficiency_B = eff_vals_B,
      mean_eff_A = mean(eff_vals_A),
      mean_eff_B = mean(eff_vals_B),
      sd_eff_A = sd(eff_vals_A),
      sd_eff_B = sd(eff_vals_B),
      dispersion_s = dispersion_s,
      seed = seed
    )
  }

  return(list(PseudoA = pseudo_A, PseudoB = pseudo_B, params = params))
}


# Spike-in region selection -----------------------------------------------

#' Select random genomic regions for spike-in DMRs (legacy)
#'
#' Samples contiguous regions from the data to serve as ground-truth DMRs.
#' For sparse data, prefer select_dense_spikein_regions() instead.
#'
#' @param dt Reference data.table (any sample; needs chr, pos columns).
#' @param n_regions Number of DMR regions to select.
#' @param region_width_bp Width of each region in base pairs.
#' @param min_sites Minimum number of sites a region must contain to be valid.
#' @param seed Random seed.
#' @return data.table with columns: region_id, chr, start, end, n_sites
select_spikein_regions <- function(dt,
                                   n_regions = 300,
                                   region_width_bp = 500,
                                   min_sites = 5,
                                   seed = 123) {
  set.seed(seed)
  
  # Get unique chromosomes and their site ranges
  chr_ranges <- dt[, .(min_pos = min(pos), max_pos = max(pos), n = .N), by = chr]
  chr_ranges <- chr_ranges[max_pos - min_pos > region_width_bp * 2]
  
  regions <- data.table(
    region_id = integer(),
    chr = character(),
    start = integer(),
    end = integer(),
    n_sites = integer()
  )
  
  attempts <- 0
  max_attempts <- n_regions * 20
  
  while (nrow(regions) < n_regions && attempts < max_attempts) {
    attempts <- attempts + 1
    
    # Pick a random chromosome weighted by number of sites
    chr_pick <- sample(chr_ranges$chr, 1, prob = chr_ranges$n)
    chr_info <- chr_ranges[chr == chr_pick]
    
    # Pick a random start position
    start_pos <- sample(chr_info$min_pos:(chr_info$max_pos - region_width_bp), 1)
    end_pos <- start_pos + region_width_bp
    
    # Count sites in this region
    n_sites_in_region <- dt[chr == chr_pick & pos >= start_pos & pos <= end_pos, .N]
    
    if (n_sites_in_region < min_sites) next
    
    # Check for overlap with existing regions
    if (nrow(regions) > 0) {
      overlaps <- regions[chr == chr_pick & start <= end_pos & end >= start_pos]
      if (nrow(overlaps) > 0) next
    }
    
    regions <- rbind(regions, data.table(
      region_id = nrow(regions) + 1L,
      chr = chr_pick,
      start = start_pos,
      end = end_pos,
      n_sites = n_sites_in_region
    ))
  }
  
  if (nrow(regions) < n_regions) {
    warning(sprintf("Only found %d non-overlapping regions (requested %d)",
                    nrow(regions), n_regions))
  }
  
  message(sprintf("Selected %d spike-in regions (median %d sites/region)",
                  nrow(regions), median(regions$n_sites)))
  
  return(regions)
}


#' Select spike-in regions at naturally dense site clusters
#'
#' Scans the data for regions where sites are closely spaced, suitable for
#' DMR calling by tools like metilene. Uses an efficient two-pointer algorithm.
#'
#' @param dt Reference data.table (any sample; needs chr, pos columns).
#' @param n_regions Number of spike-in regions to select.
#' @param region_width_bp Maximum width of each region in base pairs.
#' @param min_sites Minimum sites within a region to be eligible.
#' @param max_median_spacing Maximum median inter-site spacing in bp.
#' @param seed Random seed.
#' @return data.table with columns: region_id, chr, start, end, n_sites, median_spacing
#' @noRd
select_dense_spikein_regions <- function(dt,
                                         n_regions = 300,
                                         region_width_bp = 2000,
                                         min_sites = 10,
                                         max_median_spacing = 200,
                                         seed = 123) {
  set.seed(seed)
  
  chr_list <- unique(dt$chr)
  candidates <- list()
  
  message("Scanning for dense regions...")
  t0 <- Sys.time()
  
  for (ch in chr_list) {
    chr_dt <- dt[chr == ch]
    if (nrow(chr_dt) < min_sites) next
    
    setorder(chr_dt, pos)
    positions <- chr_dt$pos
    n <- length(positions)
    
    # Two-pointer scan
    right <- 1L
    left <- 1L
    
    while (left <= n - min_sites + 1L) {
      # Advance right pointer to furthest site within the window
      while (right < n && (positions[right + 1L] - positions[left]) <= region_width_bp) {
        right <- right + 1L
      }
      
      n_in_window <- right - left + 1L
      
      if (n_in_window >= min_sites) {
        spacings <- diff(positions[left:right])
        med_spacing <- median(spacings)
        
        if (med_spacing <= max_median_spacing) {
          candidates[[length(candidates) + 1L]] <- data.table(
            chr = ch,
            start = positions[left],
            end = positions[right],
            n_sites = n_in_window,
            median_spacing = med_spacing
          )
          
          # Skip ahead past this region to avoid heavy overlap
          left <- left + max(1L, as.integer(n_in_window / 2))
          next
        }
      }
      
      left <- left + 1L
    }
  }
  
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  candidates_dt <- rbindlist(candidates)
  message(sprintf("Found %d candidate dense regions in %.1f seconds",
                  nrow(candidates_dt), elapsed))
  
  if (nrow(candidates_dt) == 0) {
    stop("No dense regions found. Try increasing region_width_bp or decreasing min_sites.")
  }
  
  # Greedy non-overlapping selection: pick densest first
  setorder(candidates_dt, -n_sites)
  
  selected <- data.table()
  
  for (i in seq_len(nrow(candidates_dt))) {
    if (nrow(selected) >= n_regions) break
    
    r <- candidates_dt[i]
    
    if (nrow(selected) > 0) {
      overlaps <- selected[chr == r$chr & start <= r$end & end >= r$start]
      if (nrow(overlaps) > 0) next
    }
    
    selected <- rbind(selected, r)
  }
  
  selected[, region_id := seq_len(.N)]
  
  # Fix data.table internal reference after rbind loop
  selected <- selected[]
  
  # %g, not %d: with an even number of regions the median can be x.5, which
  # %d rejects (it crashed whenever the median site count was not whole).
  message(sprintf("Selected %d dense regions (median %g sites, median spacing %.0f bp)",
                  nrow(selected), median(selected$n_sites),
                  median(selected$median_spacing)))
  
  return(selected)
}


#' Select spike-in regions across a range of site densities
#'
#' [select_dense_spikein_regions()] takes the densest regions in the genome,
#' which is where a DMR is easiest to call: with 300 regions genome-wide they
#' held a median of 156 sites each, against the 10 metilene needs, and every
#' method detected nearly all of them. This selector samples regions from
#' several density strata instead, so sensitivity is measured over the range
#' of regions a real analysis meets.
#'
#' Each chromosome is tiled into `region_width_bp` windows. A window is
#' eligible if it holds at least `min_sites` sites with a median spacing of at
#' most `max_median_spacing`. Eligible windows are ranked by site count and cut
#' into `n_strata` equal-sized strata, and the same number of regions is drawn
#' at random from each. A region runs from the first to the last site of its
#' window, so regions never overlap.
#'
#' @param dt Reference data.table (any sample; needs `chr`, `pos`).
#' @param n_regions Number of regions to select, split evenly across strata.
#' @param region_width_bp Window width in base pairs.
#' @param min_sites Minimum sites for a window to be eligible.
#' @param max_median_spacing Maximum median inter-site spacing in bp.
#' @param n_strata Number of density strata (default 3: low, medium, high).
#' @param seed Random seed; different seeds select different regions.
#' @return data.table with `region_id`, `chr`, `start`, `end`, `n_sites`,
#'   `median_spacing` and `density_stratum`.
#' @noRd
select_stratified_spikein_regions <- function(dt,
                                              n_regions = 300,
                                              region_width_bp = 2000,
                                              min_sites = 10,
                                              max_median_spacing = 200,
                                              n_strata = 3,
                                              seed = 123) {
  n_strata <- as.integer(n_strata)
  stopifnot(n_strata >= 1L, n_regions >= n_strata)
  region_width_bp <- as.integer(region_width_bp)

  sites <- data.table(chr = as.character(dt$chr), pos = as.integer(dt$pos))
  setorder(sites, chr, pos)
  win <- sites[, .(start = pos[1L], end = pos[.N], n_sites = .N,
                   median_spacing = if (.N > 1L) as.numeric(stats::median(diff(pos)))
                                    else NA_real_),
               by = .(chr, w = pos %/% region_width_bp)]
  win <- win[n_sites >= min_sites & !is.na(median_spacing) &
               median_spacing <= max_median_spacing]
  if (nrow(win) < n_regions) {
    stop(sprintf(paste0(
      "select_stratified_spikein_regions: only %d eligible windows for %d ",
      "regions. Lower n_spikein_regions or min_sites, or raise ",
      "max_median_spacing."), nrow(win), n_regions), call. = FALSE)
  }

  # Equal-sized strata by site count; ties are split by genomic order.
  setorder(win, n_sites, chr, start)
  win[, stratum_i := ceiling(seq_len(.N) * n_strata / .N)]
  stratum_names <- if (n_strata == 3L) c("low", "medium", "high")
                   else paste0("D", seq_len(n_strata))

  per_stratum <- rep(n_regions %/% n_strata, n_strata)
  extra <- n_regions %% n_strata
  if (extra > 0L) per_stratum[seq_len(extra)] <- per_stratum[seq_len(extra)] + 1L

  set.seed(seed)
  selected <- rbindlist(lapply(seq_len(n_strata), function(k) {
    pool <- win[stratum_i == k]
    pool[sort(sample.int(nrow(pool), per_stratum[k]))]
  }))
  selected[, density_stratum := stratum_names[stratum_i]]
  setorder(selected, chr, start)
  selected[, region_id := seq_len(.N)]
  selected <- selected[, .(region_id, chr, start, end, n_sites, median_spacing,
                           density_stratum)]

  ranges <- win[, .(lo = min(n_sites), hi = max(n_sites)), keyby = stratum_i]
  message(sprintf(
    "Selected %d spike-in regions from %d eligible windows, by density: %s",
    nrow(selected), nrow(win),
    paste(sprintf("%s %d (%d-%d sites)", stratum_names, per_stratum,
                  ranges$lo, ranges$hi), collapse = "; ")))
  selected[]
}


# Spike-in DMR injection --------------------------------------------------

#' Inject spike-in DMRs into a sample
#'
#' For sites within spike-in regions, shift the methylation rate by a specified
#' effect size, then resample mc from Binomial(cov, new_rate).
#'
#' Direction is chosen based on the mean baseline rate of each region to
#' maximize the achievable effect. Regions with high baseline rates receive
#' decreasing effects; regions with low baseline rates receive increasing
#' effects. This avoids wasting injections on clamped sites that cannot
#' move in the chosen direction.
#'
#' @param dt data.table of methylation data for one sample.
#' @param regions data.table of spike-in regions (from select_spikein_regions
#'   or select_dense_spikein_regions).
#' @param effect_size Numeric scalar: amount to shift rates.
#' @param direction Character: "auto" (default, rate-aware), "increase",
#'   "decrease", or "both" (random per region, legacy behavior).
#' @param low_rate_threshold Numeric: regions with mean rate below this get
#'   "increase" direction. Default 0.4.
#' @param high_rate_threshold Numeric: regions with mean rate above this get
#'   "decrease" direction. Default 0.6.
#' @param seed Random seed.
#' @return List with:
#'   \item{data}{Modified data.table}
#'   \item{truth}{data.table mapping region_id to injected effect per site}
#'   \item{stats}{Summary of achievable effects across regions}
#' @noRd
inject_spikein_dmrs <- function(dt,
                                regions,
                                effect_size = 0.15,
                                direction = "auto",
                                low_rate_threshold = 0.4,
                                high_rate_threshold = 0.6,
                                seed = NULL) {
  stopifnot(
    is.data.table(dt),
    is.data.table(regions),
    direction %in% c("auto", "increase", "decrease", "both")
  )
  
  if (!is.null(seed)) set.seed(seed)
  
  out <- copy(dt)
  
  # Track ground truth
  truth_list <- list()
  n_injected <- 0L
  n_skipped <- 0L
  achievable_effects <- numeric(nrow(regions))
  
  for (i in seq_len(nrow(regions))) {
    r <- regions[i]
    
    # Find sites in this region
    site_idx <- which(out$chr == r$chr & out$pos >= r$start & out$pos <= r$end)
    
    if (length(site_idx) == 0) {
      n_skipped <- n_skipped + 1L
      next
    }
    
    old_rates <- out$rate[site_idx]
    mean_rate <- mean(old_rates)
    
    # Determine direction
    dir_sign <- if (direction == "auto") {
      if (mean_rate < low_rate_threshold) {
        1L   # room to increase
      } else if (mean_rate > high_rate_threshold) {
        -1L  # room to decrease
      } else {
        # Middle range: pick direction with most room to move
        room_up   <- 1 - mean_rate
        room_down <- mean_rate
        if (room_up >= room_down) 1L else -1L
      }
    } else if (direction == "increase") {
      1L
    } else if (direction == "decrease") {
      -1L
    } else {
      # "both" — legacy random behavior
      sample(c(1L, -1L), 1L)
    }
    
    # Compute new rates
    new_rates <- pmin(1, pmax(0, old_rates + dir_sign * effect_size))
    
    # Track achievable effect (actual mean shift after clamping)
    actual_mean_effect <- mean(new_rates - old_rates)
    achievable_effects[i] <- actual_mean_effect
    
    # Resample mc from Binomial(cov, new_rate)
    covs <- out$cov[site_idx]
    new_mc <- rbinom(length(site_idx), size = as.integer(covs), prob = new_rates)
    set(out, i = site_idx, j = "mc", value = new_mc)
    set(out, i = site_idx, j = "rate", 
        value = ifelse(out$cov[site_idx] > 0, new_mc / out$cov[site_idx], 0))
    
    truth_list[[i]] <- data.table(
      region_id     = r$region_id,
      chr           = r$chr,
      pos           = out$pos[site_idx],
      original_rate = old_rates,
      injected_rate = new_rates,
      actual_effect = new_rates - old_rates,
      direction     = ifelse(dir_sign == 1L, "increase", "decrease"),
      mean_baseline = mean_rate
    )
    
    n_injected <- n_injected + 1L
  }
  
  truth <- rbindlist(truth_list)
  
  # Summary statistics
  achievable_effects <- achievable_effects[achievable_effects != 0]
  stats <- list(
    n_regions_injected = n_injected,
    n_regions_skipped  = n_skipped,
    n_sites_affected   = nrow(truth),
    mean_achievable_effect = mean(abs(achievable_effects)),
    median_achievable_effect = median(abs(achievable_effects)),
    pct_regions_gt_half_effect = mean(abs(achievable_effects) >= effect_size / 2) * 100
  )
  
  message(sprintf(
    "Injected DMRs in %d regions (%d sites, effect=%.2f, median achievable=%.3f, %.0f%% >%.2f)",
    n_injected, nrow(truth), effect_size,
    stats$median_achievable_effect,
    stats$pct_regions_gt_half_effect,
    effect_size / 2
  ))
  
  return(list(data = out, truth = truth, stats = stats))
}


#' Sign of an "auto" spike-in effect
#'
#' Low-rate regions are raised and high-rate regions lowered; in between, the
#' effect goes whichever way has more room.
#'
#' @param mean_rate Mean true rate of the region before the effect.
#' @return 1L (increase) or -1L (decrease).
#' @keywords internal
.auto_spikein_sign <- function(mean_rate, low_rate_threshold = 0.4,
                               high_rate_threshold = 0.6) {
  if (mean_rate < low_rate_threshold) {
    1L
  } else if (mean_rate > high_rate_threshold) {
    -1L
  } else if ((1 - mean_rate) >= mean_rate) {
    1L
  } else {
    -1L
  }
}


#' Planted direction of each parametric spike-in region
#'
#' What [inject_spikein_parametric()] does to each region with
#' `direction = "auto"`, without injecting anything. The direction depends only
#' on the region's baseline rate, so it is the same at every effect size.
#'
#' @param ref_dt data.table of sites (`chr`, `pos`).
#' @param p Pooled true rate per site, aligned with `ref_dt`.
#' @param regions data.table with `chr`, `start`, `end` and, optionally,
#'   `target_group` ("A" or "B"; "B" when absent).
#' @param low_rate_threshold,high_rate_threshold As in
#'   [inject_spikein_parametric()].
#' @return data.table with one row per region, in the order of `regions`:
#'   `baseline_rate` (mean true rate before the effect), `direction`
#'   ("increase" or "decrease", in the target group) and `planted_sign`, the
#'   sign of the planted group A minus group B difference (+1 or -1), which is
#'   the sign convention of the `mean_diff` column of the DMR calls. All `NA`
#'   for a region without sites.
#' @export
spikein_direction <- function(ref_dt, p, regions,
                              low_rate_threshold = 0.4,
                              high_rate_threshold = 0.6) {
  stopifnot(is.data.table(ref_dt), is.data.table(regions),
            length(p) == nrow(ref_dt))
  target <- if ("target_group" %in% names(regions)) regions$target_group else
    rep("B", nrow(regions))
  chr <- ref_dt$chr
  pos <- ref_dt$pos
  baseline <- rep(NA_real_, nrow(regions))
  sgn <- rep(NA_integer_, nrow(regions))
  for (i in seq_len(nrow(regions))) {
    idx <- which(chr == regions$chr[i] & pos >= regions$start[i] &
                   pos <= regions$end[i])
    if (!length(idx)) next
    baseline[i] <- mean(p[idx])
    sgn[i] <- .auto_spikein_sign(baseline[i], low_rate_threshold,
                                 high_rate_threshold)
  }
  data.table(
    baseline_rate = baseline,
    direction     = ifelse(sgn == 1L, "increase", "decrease"),
    planted_sign  = ifelse(target == "A", sgn, -sgn)
  )
}


#' Inject spike-in DMRs into the true rate (parametric mode)
#'
#' Unlike `inject_spikein_dmrs()`, which resamples realized counts, this shifts
#' the per-site TRUE rate `p` within spike-in regions, returning a modified rate
#' vector for group B. Replicates are then drawn from this rate by
#' [.draw_parametric_rep()], so the spike-in is a genuine biological difference
#' that precedes efficiency and sampling. Direction is rate-aware ("auto"),
#' matching `inject_spikein_dmrs()`.
#'
#' @param ref_dt Reference data.table aligned to `p` (needs `chr`, `pos`).
#' @param p Per-site true rate vector (e.g. from [.pooled_rate()]).
#' @param regions Spike-in regions (region_id, chr, start, end).
#' @param effect_size Numeric scalar: amount to shift rates.
#' @param direction "auto" (default), "increase", "decrease", or "both".
#' @param low_rate_threshold Below this mean rate, regions get "increase".
#' @param high_rate_threshold Above this mean rate, regions get "decrease".
#' @param seed Optional seed (only affects direction = "both").
#' @param target_group Character vector, one of "A"/"B" per row of `regions`:
#'   which group's true rate carries that region's effect. `NULL` (default)
#'   puts every effect in group B, the original behaviour.
#' @return List with `p_A` and `p_B` (the two groups' true-rate vectors), `p`
#'   (same as `p_B`, kept for older callers) and `truth` (per-site injected
#'   effects, including the group carrying each).
#' @noRd
inject_spikein_parametric <- function(ref_dt, p, regions,
                                      effect_size = 0.15, direction = "auto",
                                      low_rate_threshold = 0.4,
                                      high_rate_threshold = 0.6,
                                      seed = NULL, target_group = NULL) {
  stopifnot(
    is.data.table(ref_dt), is.data.table(regions),
    length(p) == nrow(ref_dt),
    direction %in% c("auto", "increase", "decrease", "both")
  )
  if (!is.null(seed)) set.seed(seed)

  if (is.null(target_group)) target_group <- rep("B", nrow(regions))
  stopifnot(length(target_group) == nrow(regions),
            all(target_group %in% c("A", "B")))

  chr <- ref_dt$chr
  pos <- ref_dt$pos
  p_A <- p
  p_B <- p
  truth_list <- list()

  for (i in seq_len(nrow(regions))) {
    r <- regions[i]
    site_idx <- which(chr == r$chr & pos >= r$start & pos <= r$end)
    if (length(site_idx) == 0) next

    old_rates <- p[site_idx]
    mean_rate <- mean(old_rates)

    dir_sign <- if (direction == "auto") {
      .auto_spikein_sign(mean_rate, low_rate_threshold, high_rate_threshold)
    } else if (direction == "increase") {
      1L
    } else if (direction == "decrease") {
      -1L
    } else {
      sample(c(1L, -1L), 1L)
    }

    new_rates <- pmin(1, pmax(0, old_rates + dir_sign * effect_size))
    if (target_group[i] == "A") p_A[site_idx] <- new_rates else p_B[site_idx] <- new_rates

    truth_list[[i]] <- data.table(
      region_id     = r$region_id,
      chr           = r$chr,
      pos           = pos[site_idx],
      original_rate = old_rates,
      injected_rate = new_rates,
      actual_effect = new_rates - old_rates,
      direction     = ifelse(dir_sign == 1L, "increase", "decrease"),
      group         = target_group[i],
      mean_baseline = mean_rate
    )
  }

  truth <- rbindlist(truth_list)
  message(sprintf(
    "Parametric spike-in: %d regions, %d sites, effect=%.2f (median achievable=%.3f)",
    length(truth_list), nrow(truth), effect_size,
    if (nrow(truth)) median(abs(truth$actual_effect)) else 0
  ))

  list(p = p_B, p_A = p_A, p_B = p_B, truth = truth)
}



# Scenario definitions ----------------------------------------------------

#' Get predefined efficiency scenarios
#'
#' Each scenario assigns a per-replicate M.CviPI conversion efficiency in (0, 1]
#' (how completely the enzyme methylates accessible GpC sites; a less efficient
#' sample under-methylates and looks less accessible). Two families are defined,
#' differing in how the efficiency variation relates to the group (condition)
#' labels.
#'
#' An efficiency of e means the replicate shows, on average across the genome,
#' a fraction e of the full labeling. How that loss is spread across rate
#' levels is set by `efficiency_model` (see [.apply_efficiency()]):
#' "multiplicative" (the default, every site scaled by e) or "logit" (a shift
#' on the logit scale with the same average loss).
#'
#' @section Within-group (specificity controls):
#' `mild`, `moderate`, `severe`: explicit per-replicate efficiencies with matched
#' group MEANS, so only the within-group spread varies and there is no systematic
#' between-group bias. A well-behaved method should call few/no DMRs; these test
#' specificity, not correction.
#'
#' @section Between-group bias (the artifact to correct):
#' `aligned_*` are given as `[min, max]` efficiency RANGES per group (sampled
#' per replicate, so they adapt to any replicate count); `imbalanced_*` are
#' explicit per-replicate vectors, so their batch structure is fixed. These are
#' what make un-normalized (raw) analysis produce false positives (null) and
#' biased effects (spike-in).
#' \describe{
#'   \item{aligned (clean, group-level batch effect)}{NON-overlapping ranges:
#'     every group-A replicate is more efficient than every group-B replicate
#'     (`aligned_moderate`: A 0.83-0.93 vs B 0.68-0.78, mean gap ~0.15;
#'     `aligned_strong`: A 0.85-0.95 vs B 0.55-0.65, mean gap ~0.30). Models the
#'     case where the technical batch coincides with the condition, e.g. all of
#'     condition A processed on one day with a fresh enzyme lot and all of
#'     condition B on another day with an aged aliquot or lower SAM cofactor.
#'     Tests the idealized case for label-based correction (the batch maps onto
#'     the label) and, at the same time, the maximally confounded case for
#'     separating artifact from biology.}
#'   \item{imbalanced (per-sample variation)}{Shifted but INTERLEAVED values:
#'     group B skews lower on average, but one B replicate is more efficient
#'     than one A replicate, so the median batch split is A = 3 high / 1 low and
#'     B = 1 high / 3 low (`imbalanced_moderate`: mean gap 0.13;
#'     `imbalanced_strong`: mean gap 0.22). These were once sampled from ranges
#'     that overlapped so little that the split was usually perfectly
#'     confounded, which made ComBatMet inapplicable in the very scenarios meant
#'     to test it. Models
#'     efficiency as a per-sample nuisance (enzyme aliquot, incubation time, DNA
#'     quality) that only trends with condition, e.g. B is a tissue yielding more
#'     degraded DNA, or its samples were collected later as reagents aged, with
#'     no clean batch variable to regress out. Tests the realistic case this
#'     package targets: a per-sample artifact not captured by group labels, which
#'     a per-sample normalization should handle where a label-based one cannot.}
#' }
#'
#' @section Note:
#' Both bias families still carry a between-group MEAN efficiency shift, and
#' because DMR calling compares group means, both produce a similar confound — so
#' empirically they behave similarly, with performance driven mainly by artifact
#' magnitude (moderate vs strong) and effect size. Purely per-sample variation
#' with matched group means produces no between-group artifact at all, which is
#' why the matched-mean cases serve as specificity controls rather than
#' correction tests.
#'
#' @return Named list of scenarios, each with `label`, `efficiency_A`,
#'   `efficiency_B` (length-3 explicit vectors for within-group scenarios;
#'   length-2 `[min, max]` ranges for between-group bias scenarios).
get_efficiency_scenarios <- function() {
  list(
    # Within-group scenarios: the group means are EXACTLY equal, so there is no
    # between-group efficiency artifact for any method to legitimately detect.
    # That equality is the whole point of these scenarios -- it is what makes
    # every call a false positive -- so do not edit one group's values without
    # rebalancing the other. Each vector is length 4 to match the M-series
    # (M1 has 4 replicates); on a 3-replicate dataset .resolve_efficiencies()
    # recycles and re-centres, preserving the mean.
    mild = list(
      label = "Mild within-group variation (sd ~ 0.03)",
      # Group A: mean 0.9000, sd 0.036, range 0.87-0.95
      efficiency_A = c(0.95, 0.88, 0.87, 0.90),
      # Group B: mean 0.9000, sd 0.029, range 0.86-0.93
      efficiency_B = c(0.86, 0.93, 0.90, 0.91),
      matched_means = TRUE
    ),
    moderate = list(
      label = "Moderate within-group variation (sd ~ 0.12)",
      # Group A: mean 0.8400, sd 0.104, range 0.70-0.95
      efficiency_A = c(0.95, 0.70, 0.85, 0.86),
      # Group B: mean 0.8400, sd 0.132, range 0.65-0.95
      efficiency_B = c(0.90, 0.65, 0.95, 0.86),
      matched_means = TRUE
    ),
    severe = list(
      label = "Severe within-group variation (sd ~ 0.17)",
      # Group A: mean 0.7400, sd 0.165, range 0.55-0.95
      efficiency_A = c(0.55, 0.95, 0.75, 0.71),
      # Group B: mean 0.7400, sd 0.170, range 0.50-0.90
      efficiency_B = c(0.90, 0.50, 0.80, 0.76),
      matched_means = TRUE
    ),

    # --- Between-group bias: aligned (clean batch, non-overlapping ranges) ---
    aligned_moderate = list(
      label = "Aligned between-group bias (Δmean ~ 0.15, non-overlapping)",
      efficiency_A = c(0.83, 0.93),   # mean ~ 0.88
      efficiency_B = c(0.68, 0.78)    # mean ~ 0.73
    ),
    aligned_strong = list(
      label = "Aligned between-group bias (Δmean ~ 0.30, non-overlapping)",
      efficiency_A = c(0.85, 0.95),   # mean ~ 0.90
      efficiency_B = c(0.55, 0.65)    # mean ~ 0.60
    ),

    # --- Between-group bias: imbalanced (batch crosses the group boundary) ----
    # These exist to stress label-based correction (ComBatMet), which needs the
    # efficiency batch to CROSS the group boundary. They used to be [min, max]
    # ranges sampled with runif(), but the ranges overlapped so little that with
    # 4 draws per group all of A usually landed above all of B: the median batch
    # split then reproduced the group labels, and ComBatMet was (correctly)
    # refused as inapplicable. P(perfect confounding) was 0.99 for strong and
    # 0.65 for moderate, and seed 42 hit it in both, so ComBatMet never ran here.
    #
    # Explicit vectors fix the batch structure by construction: the median
    # split puts 3 of A and 1 of B in the high batch (A = HHHL, B = HLLL), i.e.
    # 75% confounded, the same structure as `severe`. Values stay inside the
    # original ranges and hit the stated Δmean exactly. Strong's crossing is
    # only 0.01 wide because its original ranges overlapped by only 0.01 --
    # as close to confounded as possible without being confounded.
    imbalanced_moderate = list(
      label = "Imbalanced per-sample bias (Δmean = 0.13, batch crosses groups)",
      # Group A: mean 0.855, range 0.76-0.93
      efficiency_A = c(0.93, 0.88, 0.85, 0.76),
      # Group B: mean 0.725, range 0.68-0.80
      efficiency_B = c(0.80, 0.72, 0.70, 0.68)
    ),
    imbalanced_strong = list(
      label = "Imbalanced per-sample bias (Δmean = 0.22, batch crosses groups)",
      # Group A: mean 0.8725, range 0.72-0.95
      efficiency_A = c(0.95, 0.92, 0.90, 0.72),
      # Group B: mean 0.6525, range 0.60-0.73
      efficiency_B = c(0.73, 0.65, 0.63, 0.60)
    ),

    # --- Broad, genuine group differences -----------------------------------
    # Group B's TRUE rate is raised by `effect` over 1 Mb domains covering
    # `fraction` of the genome; local spike-ins sit outside them. These measure
    # what the between-group step costs: its per-bin offset absorbs roughly
    # fraction x effect of a genome-wide-ish difference and pushes the opposite
    # shift onto everything else (chr1 prototype, 2026-10-28: at 30% of the
    # genome, domain retention 0.91 -> 0.44 and 301 opposite-direction false
    # positives). Efficiencies are the `mild` vectors, so the broad_* scenarios
    # carry no between-group artifact; broad_30_aligned adds one.
    broad_10 = list(
      label = "Broad difference, 10% of genome (+0.15), matched efficiency",
      efficiency_A = c(0.95, 0.88, 0.87, 0.90),
      efficiency_B = c(0.86, 0.93, 0.90, 0.91),
      matched_means = TRUE,
      broad = list(fraction = 0.10, effect = 0.15, domain_bp = 1e6)
    ),
    broad_30 = list(
      label = "Broad difference, 30% of genome (+0.15), matched efficiency",
      efficiency_A = c(0.95, 0.88, 0.87, 0.90),
      efficiency_B = c(0.86, 0.93, 0.90, 0.91),
      matched_means = TRUE,
      broad = list(fraction = 0.30, effect = 0.15, domain_bp = 1e6)
    ),
    broad_50 = list(
      label = "Broad difference, 50% of genome (+0.15), matched efficiency",
      efficiency_A = c(0.95, 0.88, 0.87, 0.90),
      efficiency_B = c(0.86, 0.93, 0.90, 0.91),
      matched_means = TRUE,
      broad = list(fraction = 0.50, effect = 0.15, domain_bp = 1e6)
    ),
    broad_30_aligned = list(
      label = "Broad difference, 30% of genome (+0.15), with aligned bias",
      efficiency_A = c(0.83, 0.93),   # same ranges as aligned_moderate
      efficiency_B = c(0.68, 0.78),
      broad = list(fraction = 0.30, effect = 0.15, domain_bp = 1e6)
    ),

    # --- Random per-sample efficiency: the ordinary experiment -------------
    # Every sample's efficiency is drawn from ONE distribution, whichever
    # group it is in: no built-in bias and no forced matching. With a few
    # samples per group the group means still differ by chance, and that
    # chance gap acts as a between-group bias. The draw depends on the seed
    # (.realize_scenario()), so each seed is one experiment; run many. The
    # vectors below are placeholders (the mean) until the draw is made.
    random_sd05 = list(
      label = "Random per-sample efficiency (mean 0.85, sd 0.05)",
      efficiency_A = rep(0.85, 4),
      efficiency_B = rep(0.85, 4),
      random = list(mean = 0.85, sd = 0.05, lower = 0.40, upper = 0.98)
    ),
    random_sd10 = list(
      label = "Random per-sample efficiency (mean 0.80, sd 0.10)",
      efficiency_A = rep(0.80, 4),
      efficiency_B = rep(0.80, 4),
      random = list(mean = 0.80, sd = 0.10, lower = 0.40, upper = 0.98)
    ),
    # The spread seen between replicates of the M-series (CV 0.19,
    # estimate_efficiency_sd.R).
    random_sd15 = list(
      label = "Random per-sample efficiency (mean 0.75, sd 0.15)",
      efficiency_A = rep(0.75, 4),
      efficiency_B = rep(0.75, 4),
      random = list(mean = 0.75, sd = 0.15, lower = 0.40, upper = 0.98)
    )
  )
}


#' Draw the efficiencies of a random-efficiency scenario
#'
#' Scenarios with a `random` entry (`mean`, `sd`, `lower`, `upper`) have no
#' fixed efficiencies: each sample's is drawn from one truncated normal
#' distribution, the same for both groups. The draw depends only on the
#' scenario name and `seed`, so the null and spike-in layers of one run see
#' the same experiment, and it leaves the random number stream untouched.
#' Other scenarios are returned unchanged.
#'
#' @param sc One scenario from [get_efficiency_scenarios()].
#' @param sc_name Its name.
#' @param n_reps Samples per group.
#' @param seed Run seed.
#' @return `sc` with `efficiency_A` and `efficiency_B` of length `n_reps`.
#' @keywords internal
.realize_scenario <- function(sc, sc_name, n_reps, seed) {
  if (is.null(sc$random)) return(sc)
  r <- sc$random
  stopifnot(r$sd > 0, r$lower < r$mean, r$mean < r$upper, r$upper <= 1, r$lower > 0)
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = globalenv())
  on.exit(if (had_seed) assign(".Random.seed", old_seed, envir = globalenv())
          else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
            rm(".Random.seed", envir = globalenv()), add = TRUE)
  set.seed(as.integer(seed) + 7000L + sum(utf8ToInt(sc_name)))
  # Truncated normal by inversion.
  lo <- stats::pnorm(r$lower, r$mean, r$sd)
  hi <- stats::pnorm(r$upper, r$mean, r$sd)
  eff <- stats::qnorm(stats::runif(2L * n_reps, lo, hi), r$mean, r$sd)
  sc$efficiency_A <- eff[seq_len(n_reps)]
  sc$efficiency_B <- eff[n_reps + seq_len(n_reps)]
  sc
}


#' Get predefined effect sizes for spike-in simulation
#'
#' @return Numeric vector of effect sizes to test.
get_effect_sizes <- function() {
  c(0.10, 0.15, 0.20, 0.30)
}




# Broad-domain scenarios --------------------------------------------------

#' Choose broad domains that differ genuinely between groups
#'
#' Splits each chromosome into `domain_bp` windows and samples domains from
#' the windows that contain sites and do not overlap any region in `exclude`
#' (e.g. spike-in regions). The number sampled is `fraction` of ALL windows
#' with sites, so the domains cover the same share of the genome whether or
#' not regions are excluded. (It used to be `fraction` of the windows left
#' after exclusion: with 300 spike-in regions on one chromosome, "30%" was
#' 11%.) If too few windows are free, all of them are used, with a warning.
#'
#' @param ref_dt data.table of sites (`chr`, `pos`).
#' @param fraction Fraction of the windows with sites to make domains.
#' @param domain_bp Window width.
#' @param exclude Optional data.table of regions (`chr`, `start`, `end`) that
#'   domains must avoid.
#' @param seed Random seed.
#' @return data.table with `chr`, `start`, `end`, `win`.
#' @keywords internal
.select_broad_domains <- function(ref_dt, fraction, domain_bp = 1e6,
                                  exclude = NULL, seed = 1) {
  stopifnot(fraction > 0, fraction < 1)
  domain_bp <- as.integer(domain_bp)
  cand <- unique(data.table(chr = as.character(ref_dt$chr),
                            win = ref_dt$pos %/% domain_bp))
  n_want <- round(fraction * nrow(cand))
  if (!is.null(exclude) && nrow(exclude)) {
    ex <- unique(rbindlist(lapply(seq_len(nrow(exclude)), function(i) {
      data.table(chr = as.character(exclude$chr[i]),
                 win = seq(exclude$start[i] %/% domain_bp, exclude$end[i] %/% domain_bp))
    })))
    cand <- cand[!ex, on = c("chr", "win")]
  }
  if (n_want > nrow(cand)) {
    warning(sprintf(paste0(
      ".select_broad_domains: %d domains wanted (%.0f%% of windows with sites) ",
      "but only %d windows avoid the excluded regions; using all of them."),
      n_want, 100 * fraction, nrow(cand)), call. = FALSE)
    n_want <- nrow(cand)
  }
  set.seed(seed)
  pick <- cand[sort(sample(.N, n_want))]
  pick[, `:=`(start = win * domain_bp, end = win * domain_bp + domain_bp - 1L)]
  pick[]
}


#' Which sites lie inside broad domains
#'
#' @param ref_dt data.table of sites (`chr`, `pos`).
#' @param domains data.table from [.select_broad_domains()].
#' @return Logical vector, one per site.
#' @keywords internal
.in_domains <- function(ref_dt, domains) {
  if (is.null(domains) || !nrow(domains)) return(rep(FALSE, nrow(ref_dt)))
  domain_bp <- domains$end[1] - domains$start[1] + 1L
  key_sites <- paste(ref_dt$chr, ref_dt$pos %/% domain_bp)
  key_sites %in% paste(domains$chr, domains$win)
}


#' Raise the true rate inside broad domains
#'
#' @param ref_dt data.table of sites aligned to `p`.
#' @param p True-rate vector.
#' @param domains data.table from [.select_broad_domains()].
#' @param effect Amount added to the true rate (clamped to 1).
#' @return Modified rate vector.
#' @keywords internal
.apply_broad_shift <- function(ref_dt, p, domains, effect) {
  inside <- .in_domains(ref_dt, domains)
  p[inside] <- pmin(1, p[inside] + effect)
  p
}
