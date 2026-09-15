#!/bin/bash

set -veuo pipefail

## AUTHOR: LAUREN SPOR
## DATE RAN: FEB 25, 2026

# impute HP genotypes into 1,285 WGS Samoans
# run with WGS scaffold that includes monomorphic variants
# WGS data is available through dbGaP at phs000972.v6.p1

REF=genomes/phased/wgs_1KG_HP_phased
WGS=~/imputation/snv/wgs/autosomes/chr16.refpanel.vcf.gz # available on dbGaP
INT=impute/sam_wgs_mono/wgs_filt_mono.vcf.gz
OUT=impute/sam_wgs_mono/wgs_HP_mono

# this WGS file is already phased. This includes monomorphic vars
# IDs are sample instead of subject
bcftools view $WGS \
    -r chr16:71554505-72561055 \
    -Oz -o $INT --write-index=tbi
    
bcftools index -n $INT

minimac4 \
  ${REF}.msav \
  $INT \
  --output $OUT.vcf.gz \
  --format GT,DS \
  --threads 10 \
  --chunk 100000000

bcftools index -t $OUT.vcf.gz

echo Finished imputation

bcftools view -r chr16:72057479 $OUT.vcf.gz | grep -v "##" | cut -f1-8

      
echo finished