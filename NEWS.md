# SMFsim 0.9.0

The version used for the SMFnorm manuscript.

* Null and spike-in simulations of labeling efficiency under a multiplicative
  and a logit model, with replicate noise calibrated to real replicates.
* Scenarios with efficiency varying within groups, differing between groups,
  drawn at random per sample, and with genuine broad differences.
* Comparison of raw data, downsampling, SMFnorm (with and without its
  between-group step) and ComBat-met, with differential regions called by
  metilene.
* Multi-seed runs and summaries, and the scripts that produce the manuscript
  figures and tables (`inst/scripts/`, `inst/slurm/`).
* Depends on fixed versions of SMFnorm and ComBatMet (see `Remotes` in
  `DESCRIPTION`).
