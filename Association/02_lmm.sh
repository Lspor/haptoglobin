#!/bin/bash

#SBATCH --array=1-4

## AUTHOR: LAUREN SPOR
## DATE Updated: November 18, 2026

set -veuo pipefail

TRAIT_LIST=( glucose hdl ldl chol log_tri )
      
TRAIT=${TRAIT_LIST[$SLURM_ARRAY_TASK_ID]}

echo "Running pipeline for $TRAIT"

# clear any old tables:
rm -f "${TRAIT}_results.csv"

for MODEL in dose hp_rec; do
  for INT in F T; do
    for BMI in F T; do
      Rscript 03_lmm.R "$TRAIT" "$MODEL" "$INT" "$BMI"
    done
  done
done

echo "Complete"
