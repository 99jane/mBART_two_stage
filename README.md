# A Two-Stage Bayesian Adaptive Enrichment Design with Primary Endpoint Decisions Informed by Auxiliary Endpoints

This repository contains R, Stan and Slurm scripts for a simulation study of adaptive enrichment trials. The design first screens for treatment-related harm and then identifies a subgroup that may benefit from treatment. The study compares joint mBART, primary-endpoint BART and a Bayesian hierarchical model (BHM). All participant data are simulated.

## Run one trial locally

Install the two packages needed for [Example.R](Example.R) in R.

```r
install.packages(c("BART", "dplyr"))
```

From the repository root, run the following command in a terminal.

```sh
Rscript --vanilla Example.R
```

The example uses the original DGP 1 alternative, fitting and screening functions. It requires no cluster, Stan installation or input data files. Only the sampling lengths are shortened to **32 warm-up iterations and 64 retained draws** per mBART component. Use the full settings below for statistical analyses.

To inspect the trial in R, run the following from the repository root.

```r
source("Example.R")
trial <- run_example(seed = 17L, eta = 0.80)
trial$summary
head(trial$enrolled)
head(trial$ate_draws)
```

The summary shows cumulative enrollment, estimated eligible and treatment-sensitive proportions, the subgroup average treatment effect (ATE), the posterior probability of benefit and the decision at each analysis. With R 4.4.1, BART 2.9.9 and dplyr 1.1.4, the default example continued at 600 participants and declared efficacy at 1,000. This single trial illustrates the workflow. Estimating power requires repeated trials.

## Trial workflow

1. Fit mBART to the first 400 participants. Exclude profiles with posterior probability of harm at least η from subsequent recruitment. Keep this eligibility rule fixed.
2. Enroll 200 eligible participants and refit using all 600 participants. Identify eligible profiles with posterior probability of benefit at least η. Assess subgroup size, efficacy and treatment-effect futility.
3. If the trial continues, enroll 400 participants who pass both screening rules. Refit using all 1,000 participants and make the final decision.

The code uses `D` for the adverse primary event and `Y` for the favorable auxiliary response (Y and Z in the manuscript). A positive effect indicates a reduction in primary-event risk. Both prevalence estimates use all 5,000 fixed reference profiles from the initially eligible population. The subgroup ATE averages effects over selected profiles only. The minimum eligible and sensitive proportions are both 0.10.

## Repository guide

| Location | Purpose |
|---|---|
| [func.R](func.R) and [func_select.R](func_select.R) | Fitting, posterior prediction, screening and subgroup decisions |
| [Dannie_mv_logit.stan](Dannie_mv_logit.stan) | Joint hierarchical logistic model |
| [Alt1](Alt1/code), [Alt2](Alt2/code), [Alt3](Alt3/code) | Alternatives with tree-structured, linear and nonlinear treatment effects |
| [Null1](Null1/code), [Null2](Null2/code), [Null3](Null3/code) | Corresponding global null scenarios |
| [SSNull1](SSNull1/code), [SSNull2](SSNull2/code), [SSNull3](SSNull3/code) | Small-subgroup null scenarios with 5% prevalence |
| [Harm](Harm/code) | HIV vaccine trial illustration and calibration |
| [BHM_recal](BHM_recal) | Summaries for separately calibrated BHM runs |

Each scenario's `code/` directory contains a data generator (`*_DGP.R`), trial drivers (`*_mBART.R`, `*_Tree.R`, `*_BHM.R`), Slurm scripts and a summary script. `Tree` denotes univariate BART.

## Full simulations on a cluster

| Setting | Main study | HIV illustration | HIV calibration |
|---|---|---|---|
| Cumulative enrollment | 400, 600, 1,000 | 2,000, 3,000, 5,000 | 2,000, 3,000, 5,000 |
| Trials per configuration | 1,000 | 1,000 | 500 |
| Classification threshold η | 0.60 to 0.90 by 0.05 | 0.60 to 0.90 by 0.05 | 0.80 |

Each mBART probit component and univariate BART use one chain, 200 trees, 100 candidate cutpoints, 2,000 warm-up iterations and 10,000 retained draws. BHM uses three Stan chains with 2,000 warm-up iterations and 10,000 retained draws per chain.

The drivers also use MASS, rpart, rpart.plot, ggplot2, tidyr and pROC. BHM requires rstan and a compatible C++ toolchain. Some diagnostics use posterior. Plotting uses tidyverse and patchwork.

Before submission, adapt the original cluster settings in a working copy.

- Replace the absolute project paths in the R and shell scripts, including source files, the Stan model and Slurm log paths. Set `SCRATCH` to the parent directory of `mBART_two_stage`.
- Check the R module, resource requests, array size and email directives. Create the log directories specified in the Slurm headers.
- Run scripts that use relative filenames from the corresponding scenario's `code/` directory.

For one full-length trial in a compute session, start at the repository root.

```sh
cd Alt1/code
Rscript --vanilla Alt1_mBART.R 17 17 3000 3000 0.80
```

The arguments are the first and last trial IDs (inclusive), the two candidate pool sizes and η. Each ID is the trial seed. For a full array, run `sbatch Alt1_mBART.sh` from the same directory. The optional [pilot script](run_mBART_pilot.sh) runs one full-length Alt1 or Null1 trial with separate output.

## Summaries and reproducibility

Trial results are stored under `$SCRATCH/mBART_two_stage/<scenario>/results/subgroup/`. The corresponding `data/subgroup/` directory holds treatment-effect outputs. Verify one record per trial ID within each configuration before pooling batches.

1. Run the scenario-specific `*_Combine_result.R` scripts after all required batches finish. Use [Harm_calibration.R](Harm/code/Harm_calibration.R) for the HIV calibration runs.
2. [Combine_result.R](Combine_result.R) joins the Alt1–3 and Null1–3 summaries and writes `Simulation_summary.csv`. The small-subgroup null and HIV summaries are separate.
3. [Visulization.R](Visulization.R) reads the CSV to plot operating characteristics. Preserve the archived CSV before regenerating it.

**Check the efficacy schedule before combining results.** In batch filenames, `eff5` corresponds to interim and final thresholds (0.995, 0.990), and `eff1` to (0.999, 0.998). The current Null1–3 BHM drivers use `eff1`, while the common-boundary summary scripts expect `eff5`. For the common-boundary comparison, generate matching BHM batches with `c = 0.005`. Keep recalibrated batches separate. The HIV summary reads `eff1` batches even though its output is named `Harm_c5_summary.rds`.

**Version notes.** Record the source revision, inputs, seeds and package versions when comparing results.

- The archived [Simulation_summary.csv](Simulation_summary.csv) predates the current DGP 2 alternative. Its sensitive-subgroup ATE is about 0.1500. The current coefficient of −0.70 gives about 0.1558 in the reference population generated with seed 2002.
- The DGP 1 global-null script uses a copula correlation of 0.60. Web Appendix B describes 0.30.
- The HIV generator uses a control risk of 28/401. Web Table 4 reports 28/400.
