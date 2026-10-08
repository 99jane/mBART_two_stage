#!/bin/bash
#SBATCH --job-name=Harm_null_Tree_c
#SBATCH --time=24:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=40G
#SBATCH --array=1-250%250
#SBATCH --output=/scratch/jiayin99/mBART_two_stage/Harm/log/slurm_%A_%a.out
#SBATCH --error=/scratch/jiayin99/mBART_two_stage/Harm/log/slurm_%A_%a.err
#SBATCH --mail-user=jiayin.chen2@mail.mcgill.ca
#SBATCH --mail-type=END,FAIL

set -euo pipefail
set -x

module load r/4.5.0

Pool1=3000
Pool2=3000
eta=0.80

B=500
RPT=10
cs=(0.001 0.002 0.003 0.004 0.005)

TASKS_PER_C=$(( (B + RPT - 1) / RPT ))
TOTAL_TASKS=$(( TASKS_PER_C * ${#cs[@]} ))

i=${SLURM_ARRAY_TASK_ID}

if (( i < 1 || i > TOTAL_TASKS )); then
    echo "ERROR: task $i out of range 1-$TOTAL_TASKS" >&2
    exit 1
fi

c_idx=$(( (i - 1) / TASKS_PER_C ))
c_value=${cs[$c_idx]}

within_block=$(( (i - 1) % TASKS_PER_C + 1 ))
iter_start=$(( (within_block - 1) * RPT + 1 ))
iter_end=$(( iter_start + RPT - 1 ))

if (( iter_end > B )); then
    iter_end=$B
fi

echo "Total tasks expected = $TOTAL_TASKS"
echo "Task $i -> eta=$eta, c=$c_value, iters=$iter_start-$iter_end"

export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export OPENBLAS_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}
export NUMEXPR_NUM_THREADS=${SLURM_CPUS_PER_TASK:-1}

Rscript /scratch/jiayin99/mBART_two_stage/Harm/code/Harm_null_Tree.R \
    "$iter_start" "$iter_end" "$Pool1" "$Pool2" "$eta" "$c_value"