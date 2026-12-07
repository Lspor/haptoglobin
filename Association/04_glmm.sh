#!/bin/bash

## AUTHOR: LAUREN SPOR
## DATE CREATED: Nov 19, 2026

set -veuo pipefail

TRAIT=t2d

echo "Running pipeline for $TRAIT"

# clear any old tables:
rm -f "${TRAIT}_results.csv"

for MODEL in dose hp_rec; do
  for BMI in F T; do
    Rscript 05_glmm.R "$TRAIT" "$MODEL" "$BMI"
  done
done

echo "Complete"
