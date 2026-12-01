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
- **Spike-in simulation** — a known set of DMRs is injected into one pseudo-group
  before efficiency scaling, creating a true biological signal that later
  undergoes the same efficiency noise model.

The package supports multiple normalization methods and explicit SMFnorm
parameter tuning for the two meaningful correction regimes:

- `rate_between_groups = FALSE` for within-group variance scenarios
- `rate_between_groups = TRUE` for systematic between-group bias scenarios

## Noise and Sampling Model

### Parametric pseudo-group construction

The main simulation model is `sim_mode = "parametric"`. In this mode, pseudo-
replicates are generated from a pooled per-site true methylation rate rather
than by cloning raw counts.

For each site:

1. A pooled true rate `p_i = sum(mc) / sum(cov)` is computed across source
   replicates.
2. Each pseudo-replicate reuses a real per-site coverage `cov_ij` from the
   source data.
3. The effective mean rate is `mu_ij = p_i * efficiency_j`.
4. If `dispersion_s` is finite, a latent rate is drawn from
   `Beta(mu_ij * s, (1 - mu_ij) * s)` and then counts are drawn from
   `Binomial(cov_ij, latent_rate)`.
5. If `dispersion_s = Inf`, the model reduces to a pure binomial draw.

This parametric design ensures the null is properly calibrated because the two
groups share no realized noise from the source replicates.

### Overdispersion

- `dispersion_s = Inf` uses a binomial model.
- Finite `dispersion_s` injects beta-binomial overdispersion.

In the current code, the `run_alpha_sweep.R` script uses `dispersion_s = 26` for
between-group bias tuning, while the within-group tuning script
(`run_within_alpha_sweep.R`) and the bias comparison script
(`run_method_comparison_bias.R`) currently use `dispersion_s = Inf`.

## Simulation Scenarios

### Within-group scenarios

These scenarios model per-replicate efficiency variation within each pseudo-
group, with no systematic mean bias between groups.

- `mild`
- `moderate`
- `severe`

These correspond to increasingly wide efficiency ranges and replicate-to-
replicate variability.

### Between-group bias scenarios

These scenarios introduce systematic differences in the pseudo-group means.
Current code uses:

- `aligned_moderate`
- `aligned_strong`
- `imbalanced_moderate`
- `imbalanced_strong`

These scenario labels are used by `run_alpha_sweep.R` and
`run_method_comparison_bias.R` to evaluate how SMFnorm performs when a
true between-group efficiency artifact is present.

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
seed per job with `inst/slurm/bias_experiment_seeds.sbatch` (which sets
`SMFSIM_SEED` and `SMFSIM_OUTPUT` for `run_bias_experiment.R`) and combine them
afterwards with `inst/scripts/summarize_seeds.R`, or `combine_seed_dirs()`.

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
install.packages(c("data.table", "ggplot2"))
BiocManager::install(c("GenomicRanges", "IRanges", "S4Vectors"))
devtools::install_github("jobrant/SMFnorm")
devtools::install_github("jobrant/SMFsim")
```

### Required external tools

- `metilene` — DMR caller (usually v0.2.8 in current scripts)

## Quick Start

```r
library(SMFsim)

config <- parse_args()
config$data_dir        <- "data/allc"
config$sample_sheet    <- "data/sample_sheet.csv"
config$wt_group_id     <- "M1"
config$output_dir      <- "results/simulation"
config$n_spikein_regions <- 300
config$region_width_bp <- 2000
config$metilene_min_cpg <- 10
config$seed            <- 42

wt_reps <- prepare_wt_replicates(config)
null_results    <- run_null_simulation(wt_reps, config)
spikein_results <- run_spikein_simulation(wt_reps, config)
```

## Recommended default config

For the current manuscript-style benchmarking, the following defaults are a good starting point:

```r
config <- parse_args()
config$data_dir          <- "data/allc"
config$sample_sheet      <- "data/sample_sheet.csv"
config$wt_group_id       <- "M1"
config$output_dir        <- "results/simulation"
config$n_spikein_regions <- 300
config$region_width_bp   <- 2000
config$metilene_min_cpg  <- 10
config$metilene_qval     <- 0.05
config$seed              <- 42
config$sim_mode          <- "parametric"
config$dispersion_s      <- Inf
config$rate_between_groups <- FALSE
config$within_alpha      <- 0.3
config$between_alpha     <- 0.8
config$methods           <- c("raw", "downsampled", "SMFnorm", "ComBatMet")
```

Adjust `dispersion_s`, `within_alpha`, `between_alpha`, and `rate_between_groups`
for the specific tuning run you are performing.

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

## Example Scripts

### Within-alpha tuning

```bash
Rscript inst/scripts/run_within_alpha_sweep.R
```

This script sweeps `within_alpha` across the within-group scenarios
(`mild`, `moderate`, `severe`) with `rate_between_groups = FALSE`.
It writes results under `results/within_alpha_sweep/`.

### Between-alpha tuning

```bash
Rscript inst/scripts/run_alpha_sweep.R
```

This script sweeps `between_alpha` across the biased scenarios with
`rate_between_groups = TRUE` and is used to tune SMFnorm when a systematic
between-group artifact is present.

### Bias comparison run

```bash
Rscript inst/scripts/run_method_comparison_bias.R
```

This script runs the full method comparison on the current between-group bias
scenarios and saves both results and figures.

### Real-data parameter test (M1 vs M2)

```bash
Rscript inst/scripts/run_real_data_parameter_test.R
```

This script runs all four methods on the real M1 vs M2 comparison and generates
parallel results for SMFnorm with `rate_between_groups = FALSE` and
`rate_between_groups = TRUE`.

### Real data comparison

```r
library(SMFsim)
config <- parse_args()
config$data_dir     <- "data/allc"
config$sample_sheet <- "data/sample_sheet.csv"
config$output_dir   <- "results/real_data"
config$metilene_min_cpg <- 5
run_real_data_comparison(config, group_A = "M1", group_B = "M2")
```

Both groups need replicates that are separate labeling reactions.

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
│   ├── SMFsim-package.R
│   ├── 01_simulate_efficiency.R
│   ├── 02_run_methods.R
│   ├── 03_evaluate.R
│   ├── 04_run_simulation.R
│   ├── 05_plot_results.R
│   ├── 06_additional_figures.R
│   └── 07_real_data_comparison.R
├── inst/
│   └── scripts/
│       ├── simulation_testing.R
│       ├── run_alpha_sweep.R
│       ├── run_within_alpha_sweep.R
│       ├── run_method_comparison_bias.R
│       └── run_real_data_parameter_test.R
├── data/
├── results/
├── DESCRIPTION
├── NAMESPACE
└── README.md
```

## Key Concepts

- `sim_mode = "parametric"`: the default recommended mode for null and
  spike-in simulations.
- `dispersion_s`: finite values inject beta-binomial overdispersion; `Inf`
  reduces to simple binomial sampling.
- `rate_between_groups`: `TRUE` corrects systematic between-group artifacts;
  `FALSE` corrects only within-group rate variation.
- `within_alpha` and `between_alpha`: SMFnorm tuning parameters that control
  shrinkage strength for within-group and between-group rate normalization.

## License

GPL-3.0 — see [LICENSE](LICENSE) for details.
