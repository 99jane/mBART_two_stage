#!/bin/bash
#SBATCH --job-name=chain_Null2
#SBATCH --time=15:00:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=25G
#SBATCH --chdir=/scratch/jiayin99/mBART_two_stage/Null2/code
#SBATCH --output=/scratch/jiayin99/mBART_two_stage/Null2/log/chain_Null2_%j.out
#SBATCH --error=/scratch/jiayin99/mBART_two_stage/Null2/log/chain_Null2_%j.err

set -euo pipefail

code_dir="/scratch/jiayin99/mBART_two_stage/Null2/code"
chain_script="${code_dir}/Null2_chain.sh"
retry_seconds=300

scripts=(
  "${code_dir}/Null2_BHM.sh"
  "${code_dir}/Null2_Tree.sh"
)

index=${1:-0}

if [ "$index" -lt 0 ] || [ "$index" -ge "${#scripts[@]}" ]; then
  echo "ERROR: index=${index} is out of range"
  exit 1
fi


submit_with_retry() {
  local submitted_output
  local submit_status

  while true; do
    echo "$(date): Attempting: sbatch $*" >&2

    if submitted_output=$(sbatch --parsable "$@" 2>&1); then
      submitted_output=${submitted_output%%;*}
      echo "$(date): Submission succeeded: ${submitted_output}" >&2
      printf '%s\n' "${submitted_output}"
      return 0
    else
      submit_status=$?

      echo "$(date): Submission failed:" >&2
      echo "${submitted_output}" >&2

      if [[ "${submitted_output}" == *"AssocMaxSubmitJobLimit"* ]]; then
        echo "Job limit reached. Retrying in ${retry_seconds} seconds." >&2
        sleep "${retry_seconds}"
      else
        echo "Non-retryable submission error." >&2
        return "${submit_status}"
      fi
    fi
  done
}


# Submit current job
current_script="${scripts[$index]}"

echo "Chain step ${index}: ${current_script}"

job_id=$(submit_with_retry "${current_script}")

echo "Submitted ${current_script}"
echo "Simulation job ID: ${job_id}"


# Schedule next launcher
next_index=$((index + 1))

if [ "$next_index" -lt "${#scripts[@]}" ]; then

  next_launcher_id=$(
    submit_with_retry \
      --dependency=afterany:"${job_id}" \
      "${chain_script}" \
      "${next_index}"
  )

  echo "Next launcher ID: ${next_launcher_id}"
  echo "It will start after job ${job_id} finishes."

else
  echo "All two scripts have now been scheduled."
fi