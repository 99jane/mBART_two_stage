#!/bin/bash
#SBATCH --job-name=Null1_debug
#SBATCH --time=04:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=25G
#SBATCH --output=/scratch/jiayin99/mBART_two_stage/Null1/log/debug_%j.out
#SBATCH --error=/scratch/jiayin99/mBART_two_stage/Null1/log/debug_%j.err
#SBATCH --mail-user=jiayin.chen2@mail.mcgill.ca
#SBATCH --mail-type=END,FAIL

set -euo pipefail
set -x

module load r/4.5.0

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

export SCRATCH=/scratch/jiayin99

CODE_DIR=/scratch/jiayin99/mBART_two_stage/Null1/code

test -d "${CODE_DIR}"
test -f "${CODE_DIR}/Null1_mBART.R"
test -f "${CODE_DIR}/Null1_DGP.R"
test -f /scratch/jiayin99/mBART_two_stage/func.R
test -f /scratch/jiayin99/mBART_two_stage/func_select.R

cd "${CODE_DIR}"

# Exactly one simulation replicate:
# iter_start=1, iter_end=1, Pool1=3000, Pool2=3000, eta=0.75
Rscript Null1_mBART.R 1 2 2000 2000 0.8

echo "Null1 single-replicate debug run completed successfully."
