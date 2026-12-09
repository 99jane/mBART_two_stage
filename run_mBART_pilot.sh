#!/bin/bash
#SBATCH --job-name=mBART_pilot
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=25G
#SBATCH --output=mBART_pilot_%j.out

set -euo pipefail

# Submit one replicate with: sbatch run_mBART_pilot.sh Alt1 (or Null1).
scenario=${1:-Alt1}
case "$scenario" in
  Alt1|Null1) ;;
  *) echo "Usage: sbatch run_mBART_pilot.sh [Alt1|Null1]" >&2; exit 2 ;;
esac

module load r/4.5.0
project=/scratch/jiayin99/mBART_two_stage
# The R drivers use SCRATCH for their output and the project path for their source files.
export SCRATCH="$project/pilot/${SLURM_JOB_ID:?Submit this script with sbatch}"
Rscript "$project/$scenario/code/${scenario}_mBART.R" 1 1 3000 3000 0.75

result_file="$SCRATCH/mBART_two_stage/$scenario/results/subgroup/${scenario}_mBART_eta75_eff5_train3000_test3000_s1_e1.rds"
echo "Pilot result: $result_file"
Rscript --vanilla - "$result_file" <<'RS'
result <- readRDS(commandArgs(trailingOnly = TRUE)[1])[[1]]
stopifnot(nrow(result) == 1L, result$id == 1L, !is.na(result$status))
print(result[, c("id", "eta", "status", "N_end", "power",
                 "rho_hat_eligible", "rho_hat_stage2", "rho_hat_stage3")],
      row.names = FALSE)
RS
