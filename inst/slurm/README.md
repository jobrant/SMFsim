# SLURM job scripts

The job scripts that produced the manuscript results, as they were run on
HiPerGator (University of Florida), with the account, QOS and notification
email replaced by placeholders. Before submitting, set:

- `YOUR_ACCOUNT`, `YOUR_QOS` and `YOUR_EMAIL` at the top of each script;
- `module load R/4.5`;
- the metilene path in `preflight.R` and in the R driver scripts.

## Layout they expect

The scripts are submitted from a working directory (the "manuscript root")
that holds the SMFsim source, the data and a `jobs/` directory:

```
<root>/
├── SMFsim/            this repository
├── data/m-series/     allc files and sample_sheet.csv
├── jobs/              a copy of this directory
└── results/           written by the jobs
```

SMFnorm must be installed. Set up and check with:

```bash
cp -r SMFsim/inst/slurm jobs
module load R/4.5
source jobs/env.sh          # data paths; SMOKE=1 for a chromosome 1 trial run
Rscript jobs/preflight.R    # packages, data files, metilene
```

Every script sources `jobs/env.sh`, which sets the data location and, with
`SMOKE=1`, restricts the run to chromosome 1 and writes under
`results/smoke/`.

## Scripts

| Script | Tasks | What it runs | Results |
|---|---|---|---|
| `null_calibration.sbatch` | 1 | Calibration gate: a true null for every method. Run first | see the script |
| `bias_seeds.sbatch` | 10 | Main benchmark: 2 efficiency models x seeds 42-46. One block set per submission (below) | `results/bias_experiment/<model>/seed_<n>/` |
| `random_efficiency_50.sbatch` | 50 | Random efficiencies, seeds 101-150, raw and SMFnorm | `results/random_efficiency_50/` |
| `random_efficiency.sbatch` | 20 | The same, seeds 101-120, all methods (first run) | `results/random_efficiency/` |
| `alpha_sweep.sbatch` | 50 | `within_alpha` and `between_alpha`, 5 values x 5 seeds each | `results/alpha_sweep/` |
| `real_null.sbatch` | 1 | Real-data null: M1 replicates split two against two | `results/real_null_M1/` |
| `bin_sweep_sim.sbatch`, `bin_sweep_real.sbatch` | 12, 1 | SMFnorm's number of rate bins, on simulated and real data | see the scripts |
| `old_configuration.sbatch` | 5 | The within-group scenarios under earlier versions of the benchmark | `results/old_configuration/` |

## The main benchmark

`bias_seeds.sbatch` runs the default blocks (`control_within`,
`bias_parametric`). The other blocks are separate submissions of the same
script, one block each, because `--export` splits its value at commas:

```bash
sbatch jobs/bias_seeds.sbatch
sbatch --export=ALL,SMFSIM_BLOCKS=control_within_only jobs/bias_seeds.sbatch
sbatch --export=ALL,SMFSIM_BLOCKS=bias_within_only    jobs/bias_seeds.sbatch
sbatch --cpus-per-task=8 --export=ALL,SMFSIM_BLOCKS=broad_between jobs/bias_seeds.sbatch
sbatch --export=ALL,SMFSIM_BLOCKS=broad_within        jobs/bias_seeds.sbatch
```

When all tasks have finished:

```bash
for MODEL in multiplicative logit; do
    Rscript SMFsim/inst/scripts/summarize_seeds.R results/bias_experiment/$MODEL
    Rscript SMFsim/inst/scripts/diagnose_spikein_calls.R results/bias_experiment/$MODEL
done
Rscript SMFsim/inst/scripts/make_manuscript_figures.R
```

The drivers load SMFsim from the source tree as each task starts, so do not
edit `SMFsim/` while tasks are queued or running.

The same steps without a scheduler are in the main README, under
"Reproducing the manuscript results".
