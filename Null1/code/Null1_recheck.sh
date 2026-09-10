#!/bin/bash
#SBATCH --job-name=Null1_BART_recheck
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=25G
#SBATCH --array=1-200%350
#SBATCH --output=/scratch/jiayin99/mBART_two_stage/Null1/log/slurm_%A_%a.out
#SBATCH --error=/scratch/jiayin99/mBART_two_stage/Null1/log/slurm_%A_%a.err
#SBATCH --mail-user=jiayin.chen2@mail.mcgill.ca
#SBATCH --mail-type=END,FAIL

set -euo pipefail
set -x

module load r/4.5.0

Pool1=3000
Pool2=3000

# Number of NEW simulations for each eta
B=1000

# Starting offset: existing simulations are 1-1000
OFFSET=1000

# Number of simulations performed by each array task
RPT=10

# Candidate eta values
etas=(0.75 0.85)

TASKS_PER_ETA=$(( (B + RPT - 1) / RPT ))
TOTAL_TASKS=$(( TASKS_PER_ETA * ${#etas[@]} ))

i=${SLURM_ARRAY_TASK_ID}

eta_idx=$(( (i-1) / TASKS_PER_ETA ))

if [ "$eta_idx" -lt 0 ] || [ "$eta_idx" -ge "${#etas[@]}" ]; then
  echo "ERROR: eta_idx=$eta_idx out of range"
  exit 1
fi

eta=${etas[$eta_idx]}

within_block=$(( (i-1) % TASKS_PER_ETA + 1 ))

iter_start=$(( OFFSET + (within_block-1)*RPT + 1 ))
iter_end=$(( iter_start + RPT - 1 ))

MAX_ITER=$(( OFFSET + B ))

if [ "$iter_end" -gt "$MAX_ITER" ]; then
  iter_end=$MAX_ITER
fi

echo "Total tasks expected = $TOTAL_TASKS"
echo "Task $i -> eta=${eta}, iters=${iter_start}-${iter_end}"

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export NUMEXPR_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}

Rscript Null1_Tree.R ${iter_start} ${iter_end} ${Pool1} ${Pool2} ${eta}