# SMFsim: Single Molecule Footprinting Simulation Framework

SMFsim is a benchmarking simulation package for exogenous methyltransferase
assays (MAPit, NOMe-seq, Fiber-seq). It generates controlled null and spike-in
experiments to evaluate how normalization methods separate technical enzyme
efficiency artifacts from real biological signal.

It is designed as a companion package for [SMFnorm](https://github.com/jobrant/SMFnorm)
and the associated manuscript, but it can also be used as a general simulation
framework for benchmarking SMF-style normalization methods.

## Core Design

SMFsim produces two complementary simulation layers:

- **Null simulation** — identical biology in both pseudo-groups, with only
  simulated per-replicate enzyme efficiency variation. Every called DMR in this
  design is a false positive.
- **Spike-in simulation** — a known set of DMRs is injected before efficiency
  scaling (half of the regions in each group by default), creating a true
  biological signal that then undergoes the same efficiency and noise model.

SMFnorm is run in its two settings, which the benchmark treats as separate
arms wherever both are informative:

- `rate_between_groups = TRUE` (within + between): removes an efficiency
  difference between the groups, and with it any real broad difference.
- `rate_between_groups = FALSE` (within-group only): keeps both.

## Noise and Sampling Model

Pseudo-replicates are generated from a pooled per-site true methylation rate
(`sim_mode = "parametric"`, the default) rather than by cloning raw counts, so
the two groups share no realized noise from the source replicates.

For each site and pseudo-replicate:

1. A pooled true rate `p_i = sum(mc) / sum(cov)` is computed across the source
   replicates.
2. The pseudo-replicate reuses a real per-site coverage `cov_ij` from the
   source data.
3. Efficiency is applied to the true rate. With
   `efficiency_model = "multiplicative"` (default) the mean is
   `p_i * efficiency_j`; with `"logit"` it is a shift on the logit scale with
   the same genome-wide loss, a shape SMFnorm's per-bin correction does not
   invert exactly.
4. A latent rate is drawn from a Beta distribution with precision
   `dispersion_s` (default 128; `Inf` gives a pure binomial), and counts from
   `Binomial(cov_ij, latent rate)`.
5. Sites within `fragment_bp` (default 50) share part of their read-sampling
   noise, with weight `fragment_rho` (default 0.59), so noise is correlated
   between neighbouring sites as it is in real data.

`dispersion_s` and `fragment_rho` were calibrated to the M1 replicates with
`inst/scripts/calibrate_replicate_noise.R`, after removing efficiency per
rate bin. `bio_region_sd` (default 0) adds region-level biological variation
between replicates as a stress test.

## Simulation Scenarios

Scenarios are defined in `get_efficiency_scenarios()`
(`R/01_simulate_efficiency.R`), four replicates per group.

| Scenarios | What differs | Driver blocks |
|---|---|---|
| `mild`, `moderate`, `severe` | Efficiency varies within groups; the group means are exactly equal | `control_within`, `control_within_only` |
| `aligned_moderate`, `aligned_strong` | Efficiency differs between groups, ranges do not overlap (mean difference about 0.15 and 0.30) | `bias_parametric`, `bias_within_only` |
| `imbalanced_moderate`, `imbalanced_strong` | Efficiency differs between groups (0.13 and 0.22) and one replicate per group crosses over | `bias_parametric`, `bias_within_only` |
| `broad_10`, `broad_30`, `broad_50`, `broad_30_aligned` | A real +0.15 difference over 1 Mb domains covering that share of the genome | `broad_between`, `broad_within` |
| `random_sd05`, `random_sd10`, `random_sd15` | Every sample's efficiency drawn at random from one distribution | `random_between`, `random_within` |

A block ending in `_within` or `_within_only` runs SMFnorm alone with its
between-group step off; the other blocks run every method, with the step on.
`control_within` and `bias_parametric` run by default. The others run only
when named in `SMFSIM_BLOCKS`.

## Methods Compared

SMFsim currently compares these methods:

- `raw` — no normalization
- `downsampled` — coverage normalization by downsampling to the minimum
  coverage across samples at each site
- `SMFnorm` — the SMFnorm normalization pipeline with `within_alpha` and
  `between_alpha` control
- `ComBatMet_balanced` — ComBat-met beta-regression batch correction
  (`ComBatMet::ComBat_met`, group protected), with a batch label that puts the
  more efficient half of each group's replicates in one batch. Every batch
  holds equal numbers from each group. `ComBatMet` is an alias for this arm.
- `ComBatMet_median` — the same correction with a batch label from a median
  split of all replicates' efficiencies, which is partially or fully
  confounded with group when the groups differ in efficiency

Both batch labels are derived from the simulated efficiencies, which an analyst
would not have. See `.efficiency_batch()`.

## Spike-in Placement and Seeds

### Density strata

Spike-in regions are sampled evenly from strata of site density
(`spikein_density = "stratified"`, the default, with
`spikein_density_strata = 3`: low, medium, high). Each chromosome is tiled into
`region_width_bp` windows; windows with at least `min_sites` sites and a median
spacing of at most `max_median_spacing` are ranked by site count and cut into
equal-sized strata. Sensitivity is reported overall
(`spikein_simulation_results.csv`) and per stratum (`spikein_by_density.csv`).

Both tables give two sensitivities. `sensitivity` counts regions with a call:
a significant segment whose difference is at least `metilene_min_effect`.
`sensitivity_significant` counts regions with a significant segment of any
size. A planted effect is observed as effect x efficiency, so at effects near
the cut `sensitivity` falls with efficiency while `sensitivity_significant`
does not.

`spikein_regions.csv` records each region's `baseline_rate`, `direction`
(increase or decrease, in its `target_group`) and `planted_sign`, the sign of
the planted group A minus group B difference.
`inst/scripts/diagnose_spikein_calls.R` reads the saved metilene output of a
multi-seed run and tabulates, per scenario, effect and method, what happened
to each region (called, significant but under the effect cut, not
significant), split by planted sign, and the number and size of the false
calls under the current and stricter calling rules.

`spikein_density = "densest"` gives the original design, which placed every
spike-in in the densest regions genome-wide. Those regions are the easiest to
call, so every method detected nearly all of them.

### Seeds

A seed changes the replicate noise, the efficiencies of range-based scenarios,
the spike-in regions and which group carries each effect. To repeat a run over
seeds in one R session:

```r
res <- run_simulation_seeds(wt_reps, config, seeds = 42:46)
res$across_seeds$spikein   # mean, sd, min, max and n_seeds per result
```

Each seed is written to `<output_dir>/seed_<n>/`. For genome-wide runs, run one
seed per job by setting `SMFSIM_SEED` and `SMFSIM_OUTPUT` for
`run_bias_experiment.R` (see "Reproducing the manuscript results") and combine
them afterwards with `inst/scripts/summarize_seeds.R`, or
`combine_seed_dirs()`.

### Input location and SMFnorm bins

`SMFSIM_DATA_DIR` and `SMFSIM_SAMPLE_SHEET` set the allc directory and sample
sheet for every driver script (`--data_dir` / `--sample_sheet` override them).
`--max_quantiles` caps SMFnorm's number of rate bins (default 50);
`SMFSIM_METHODS` restricts `run_bias_experiment.R` to some methods, e.g.
`SMFnorm` alone when sweeping the bin count.

### Disk use and ComBat-met cores

Each genome-wide metilene run writes about 1 GB of input files. They are
deleted after a completed run; `--keep_metilene_input true` keeps them (a
five-seed bias experiment is then over 1.5 TB). `SMFSIM_COMBATMET_CORES` sets
the cores ComBat-met uses (default 1); results are the same at any count.

## Installation

```r
install.packages(c("data.table", "ggplot2", "patchwork", "devtools"))
BiocManager::install(c("GenomicRanges", "IRanges", "S4Vectors"))
devtools::install_github("jobrant/SMFnorm@v0.99.0")
devtools::install_github("JmWangBio/ComBatMet@ea6763d")   # only for the ComBat-met arms
devtools::install_github("jobrant/SMFsim@v0.9.0")
```

The versions named here are the ones used for the manuscript (SMFnorm
0.99.0, ComBatMet 0.99.6), run under R 4.5. SMFnorm v0.99.0 has the same code
as the build used for the analyses; the commits since then change only
comments, formatting and package metadata.

`patchwork` is needed only by `make_manuscript_figures.R`.

### Required external tools

- `metilene` 0.2.8, the DMR caller. Its path is `config$metilene_path`
  (default `/apps/metilene/0.2.8/metilene`; the driver scripts set it near
  their top).

## Quick Start

```r
library(SMFsim)

config <- parse_args()
config$data_dir      <- "data/m-series/allc"
config$sample_sheet  <- "data/m-series/sample_sheet.csv"
config$wt_group_id   <- "M1"
config$output_dir    <- "results/simulation"
config$chr_pattern   <- "^(chr)?1$"      # chromosome 1 only, for a quick run
config$metilene_path <- "metilene"

wt_reps <- prepare_wt_replicates(config)
null_results    <- run_null_simulation(wt_reps, config)
spikein_results <- run_spikein_simulation(wt_reps, config)
```

## Default configuration

`parse_args()` returns the configuration used for the manuscript; every value
can be overridden on the command line (`--key value`). The ones that matter
most:

| Setting | Default | Meaning |
|---|---|---|
| `within_alpha`, `between_alpha` | 1, 1 | SMFnorm's alphas. They shrink site-level deviations within a rate bin; the efficiency correction is applied in full at any value, so a value below 1 is not a milder correction |
| `rate_between_groups` | `TRUE` | SMFnorm's between-group step |
| `efficiency_model` | `"multiplicative"` | or `"logit"` |
| `dispersion_s`, `fragment_rho` | 128, 0.59 | replicate noise, calibrated to M1 |
| `effect_sizes` | 0.10, 0.15, 0.20, 0.30 | planted differences |
| `n_spikein_regions` | 300 | planted regions, 2 kb each |
| `metilene_qval`, `metilene_min_effect` | 0.05, 0.1 | calling rule: Benjamini-Hochberg q over every tested segment, then the absolute mean difference |
| `methods` | raw, downsampled, SMFnorm, ComBatMet | `ComBatMet` is `ComBatMet_balanced` |
| `seed` | 42 | |

## Broad-difference blocks

SMFnorm's between-group step cannot tell a technical difference between
groups from a genuine broad one. Two optional blocks of
`inst/scripts/run_bias_experiment.R` measure what the step costs when the
difference is real: `broad_between` (step on, all methods) and `broad_within`
(step off, SMFnorm only), over the scenarios `broad_10`, `broad_30`,
`broad_50` (a +0.15 difference over that share of the genome, matched
efficiencies) and `broad_30_aligned` (the same with a between-group
efficiency bias added). They run only when named:

```bash
SMFSIM_BLOCKS=broad_between,broad_within Rscript SMFsim/inst/scripts/run_bias_experiment.R
```

In their tables `domain_retained` is the fraction of detectable 2 kb windows
inside the genuine domains that have a call, `domain_calls` the number of
calls there, and `FP` counts only calls outside the domains.

Read `FP` in these blocks against `raw` in the same block, not against the
other blocks. Raw data has about 200-270 calls outside the domains here,
against about 25-30 in `control_within`, and they are not domain edges (calls
within 2 kb of a domain are set aside). BH sets its p-value cutoff from the
number of significant tests, so the thousands of genuine domain calls raise it
(from about 5e-6 in the control to 1e-3, 4e-3 and 8e-3 at 10, 30 and 50%) and
more short null segments pass. These calls are split evenly between the two
directions, about 70% have the minimum 10 sites, and they are 1.8%, 0.7% and
0.3% of all calls, within the 5% target. At the control's cutoff they fall
back to the control level.

For the same reason, spike-in `precision`, `FDR` and `F1` in these blocks are
lower for every method than in the other blocks and are not comparable with
them; compare methods within the block.

## Random-efficiency blocks

The within-group scenarios (`mild`, `moderate`, `severe`) force the two group
means to be equal, and the bias scenarios build a difference in. An ordinary
experiment is neither: each sample has its own efficiency and, with a few
samples per group, the group means differ by chance. The scenarios
`random_sd05` (mean 0.85, sd 0.05), `random_sd10` (mean 0.80, sd 0.10) and
`random_sd15` (mean 0.75, sd 0.15, the spread seen between replicates of the
M-series) draw every sample's efficiency from one truncated normal distribution,
whichever group it is in. The draw depends on the seed, so one seed is one
experiment and the result is read across many seeds, against the realized
gap between the group means.

Two optional blocks of `inst/scripts/run_bias_experiment.R` run them:
`random_between` (all methods, SMFnorm with its between-group step on) and
`random_within` (SMFnorm only, step off). Each writes the efficiencies drawn
to `random_efficiencies.csv`.

```bash
SMFSIM_SEED=101 SMFSIM_BLOCKS=random_between,random_within \
    Rscript SMFsim/inst/scripts/run_bias_experiment.R
```

## Reproducing the manuscript results

All commands run from a directory that holds `SMFsim/` (the source, loaded
with `devtools::load_all`) and the data; SMFnorm must be installed.
`SMFSIM_DATA_DIR` and `SMFSIM_SAMPLE_SHEET` point to the allc files and the
sample sheet. Each `run_bias_experiment.R` call below is one seed of one
efficiency model, genome-wide. A full run of the default blocks with all
methods took about 3.5 hours and 48 GB. The SLURM array scripts that ran
these steps for the manuscript are in `inst/slurm/`, with their own README.

**1. Main benchmark** (five seeds, two efficiency models):

```bash
for MODEL in multiplicative logit; do
  for SEED in 42 43 44 45 46; do
    export SMFSIM_SEED=$SEED
    export SMFSIM_OUTPUT=results/bias_experiment/$MODEL/seed_$SEED
    for BLOCKS in "" control_within_only bias_within_only broad_between broad_within; do
      SMFSIM_BLOCKS=$BLOCKS Rscript SMFsim/inst/scripts/run_bias_experiment.R \
          --within_alpha 1.0 --between_alpha 1.0 --efficiency_model $MODEL
    done
  done
  Rscript SMFsim/inst/scripts/summarize_seeds.R results/bias_experiment/$MODEL
  Rscript SMFsim/inst/scripts/diagnose_spikein_calls.R results/bias_experiment/$MODEL
done
```

An empty `SMFSIM_BLOCKS` runs the default blocks (`control_within`,
`bias_parametric`) with raw, downsampled, SMFnorm and both ComBat-met arms.

**2. Random efficiencies** (50 experiments, raw and SMFnorm):

```bash
for SEED in $(seq 101 150); do
  SMFSIM_SEED=$SEED SMFSIM_METHODS=raw,SMFnorm \
  SMFSIM_BLOCKS=random_between,random_within \
  SMFSIM_OUTPUT=results/random_efficiency_50/multiplicative/seed_$SEED \
      Rscript SMFsim/inst/scripts/run_bias_experiment.R \
          --within_alpha 1.0 --between_alpha 1.0 --efficiency_model multiplicative
done
```

**3. Alpha sweeps** (SMFnorm only; alpha 0.25, 0.5, 0.75, 0.9, 1.0; seeds 42-46):

```bash
# within_alpha, between-group step off
SMFSIM_SEED=$SEED SMFSIM_METHODS=SMFnorm SMFSIM_BLOCKS=control_within_only \
SMFSIM_OUTPUT=results/alpha_sweep/multiplicative/within_$ALPHA/seed_$SEED \
    Rscript SMFsim/inst/scripts/run_bias_experiment.R \
        --within_alpha $ALPHA --between_alpha 1.0 --efficiency_model multiplicative

# between_alpha, within_alpha = 1
SMFSIM_SEED=$SEED SMFSIM_METHODS=SMFnorm SMFSIM_BLOCKS=bias_parametric,broad_between \
SMFSIM_SCENARIOS=aligned_strong,aligned_moderate,imbalanced_strong,imbalanced_moderate,broad_30 \
SMFSIM_OUTPUT=results/alpha_sweep/multiplicative/between_$ALPHA/seed_$SEED \
    Rscript SMFsim/inst/scripts/run_bias_experiment.R \
        --within_alpha 1.0 --between_alpha $ALPHA --efficiency_model multiplicative
```

**4. Real-data null** (every two-against-two split of the M1 replicates):

```bash
REAL_NULL_GROUP=M1 REAL_NULL_OUT=results/real_null_M1 \
    Rscript SMFsim/inst/scripts/validate_real_null.R
```

**5. Efficiency spread in real data:**

```bash
Rscript SMFsim/inst/scripts/estimate_efficiency_sd.R     # results/efficiency_sd/
```

**6. Figures and tables:**

```bash
Rscript SMFsim/inst/scripts/make_manuscript_figures.R    # results/figures/manuscript/
Rscript SMFsim/inst/scripts/make_overview_figure.R       # fig_main_overview, from the real data
```

| Output | Needs |
|---|---|
| `fig_main_benchmark_<model>`, `fig_null_false_positives_<model>`, `fig_spikein_sensitivity*_<model>` | step 1 (default blocks, `control_within_only`) |
| `fig_bias_settings_<model>` | step 1 (`bias_within_only`) |
| `fig_main_broad_tradeoff_<model>`, `fig_broad_tradeoff_<model>` | step 1 (`broad_between`, `broad_within`) |
| `fig_main_efficiency_gap_multiplicative`, `fig_random_efficiency_multiplicative` | steps 2 and 4 |
| `fig_alpha_sweep_within_multiplicative`, `fig_alpha_sweep_between_multiplicative` | steps 1 and 3 |
| `fig_real_null` | step 4 |
| `fig_sensitivity_direction_<model>` | step 1 (default blocks, with `diagnose_spikein_calls.R`) |
| `fig_main_overview` | the M1 replicates only |
| `fig_supp_S<n>_*` | the supplementary figures: the ones above without titles, numbered in the order of `supplementary_figures.csv` |

Figures whose results are missing are skipped. Each figure has a table of
the same numbers (`table_*.csv`).

Environment variables of `run_bias_experiment.R`: `SMFSIM_SEED`,
`SMFSIM_OUTPUT`, `SMFSIM_BLOCKS`, `SMFSIM_SCENARIOS`, `SMFSIM_METHODS`,
`SMFSIM_OVERWRITE` (write into a non-empty output directory) and
`SMFSIM_COMBATMET_CORES`. The driver uses the installed SMFnorm and the SMFsim
source tree, so do not edit SMFsim while tasks are queued or running.

## Other scripts

In `inst/scripts/`. Each file's header gives its usage.

| Script | Purpose |
|---|---|
| `calibrate_replicate_noise.R` | Calibrates `dispersion_s` and `fragment_rho` to a group of real replicates |
| `calibrate_bio_variation_2v2.R` | Which `bio_region_sd` makes the simulated null match the real one |
| `validate_null_calibration.R` | Checks the q-value handling and the null before a large run |
| `diagnose_spikein_calls.R` | What happened to each planted region, and what the false calls look like |
| `diagnose_alpha_semantics.R`, `diagnose_bio_variation_null.R` | What `within_alpha` and `between_alpha` do, on synthetic data |
| `validate_signal_preservation.R` | Whether a real local difference between two groups (at a given set of sites) is kept after normalization |
| `diagnose_efficiency_shape.R` | Whether real efficiency differences are multiplicative, additive or a logit shift (run per group; output kept in `results/efficiency_shape/`) |
| `diagnose_noise_correlation.R`, `diagnose_variance.R` | Replicate noise in real data against the simulator |
| `diagnose_replicate_pairing.R`, `diagnose_bin_resolution.R` | The batch structure among the M1 replicates and the false positives it leaves |
| `diagnose_combatmet_batch_labels.R` | Whether ComBat-met's false positives come from the batch labels |
| `diagnose_metilene_qvalues.R`, `retabulate_metilene.R` | Which p-value metilene corrects; recomputing significance from saved output |
| `diagnose_old_configuration.R` | The within-group scenarios under earlier versions of the benchmark |
| `diagnose_efficiency_M1_M2.R`, `diagnose_efficiency_Mseries_allpairs.R` | Efficiency differences within and between groups on real group comparisons |

### Real data comparison

```r
library(SMFsim)
config <- parse_args()
config$data_dir     <- "data/m-series/allc"
config$sample_sheet <- "data/m-series/sample_sheet.csv"
config$output_dir   <- "results/real_data"
run_real_data_comparison(config, group_A = "M1", group_B = "M2")
```

Runs raw, downsampled and SMFnorm (with the alphas and `rate_between_groups`
of `config`) on two real groups and compares the calls. ComBat-met is not
run on real data, because its batch labels come from the simulated
efficiencies. Both groups need replicates that are separate labeling
reactions.

## Data and Input Format

The package assumes a sample sheet with columns:

```csv
group_id,replicate,sample_id,file_name
M1,2,allc_M1N2,allc_M1N2_GCH.tsv.gz
M1,3,allc_M1N3,allc_M1N3_GCH.tsv.gz
M1,4,allc_M1N4,allc_M1N4_GCH.tsv.gz
M1,5,allc_M1N5,allc_M1N5_GCH.tsv.gz
```

The samples of the source group (`wt_group_id`, default `M1`) must be
separate labeling reactions of one condition: the simulator takes its
replicate noise and its true rates from them. Files that are one library
sequenced several times are not replicates. This is the case for the public
NOMe-seq data (PrEC, PC, HMEC, MCF7), which have one library per cell type.

Input files are expected in allc-like TSV format with columns:
`chr`, `pos`, `strand`, `site`, `mc`, `cov`.

## File Structure

```
SMFsim/
├── R/
│   ├── 01_simulate_efficiency.R     scenarios, efficiency and noise model, spike-ins
│   ├── 02_run_methods.R             raw, downsampled, SMFnorm, ComBat-met
│   ├── 03_evaluate.R                metilene calls, q-values, metrics
│   ├── 04_run_simulation.R          parse_args(), null and spike-in runs
│   ├── 05_plot_results.R            per-run figures and shared plot settings
│   ├── 06_additional_figures.R
│   ├── 07_real_data_comparison.R    two real groups, method comparison
│   └── 08_seeds.R                   multi-seed runs and summaries
├── inst/
│   ├── scripts/                     drivers, figures, calibration, diagnostics
│   └── slurm/                       the SLURM job scripts used for the manuscript
├── tests/testthat/
├── DESCRIPTION
├── NAMESPACE
└── README.md
```

## License

GPL-3.0 — see [LICENSE](LICENSE) for details.
