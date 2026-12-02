#!/bin/bash

set -veuo pipefail

## AUTHOR: LAUREN SPOR
## DATE RAN: June 9, 2026

# impute genotypes into 1,186 WGS Samoans
# run with WGS that includes monomorphic variants

REF=genomes/ref_panel/sam_1kg_phased
WGS=~/imputation/snv/wgs/autosomes/chr16.refpanel.vcf.gz
IDS_SAM_IMP=aux/wgs1186.ids
REHEADER=aux/wgs1186_reheader.ids
FILT=impute/wgs1186/wgs_filt.vcf.gz
MAP=~/imputation/sv_snv/02_phase_reference/genetic_map_hg38_withX.txt.gz
RENAME=~/imputation/sv_snv/02_phase_reference/rename_chr.txt
PHASED=impute/wgs1186/wgs_phased
IMPUTED=impute/wgs1186/wgs_imputed

## FILTER
# using the WGS data, subset the 1186 participants
# extract HP region
# reheader from sample id to subject id

bcftools view $WGS \
    -S $IDS_SAM_IMP \
    -r chr16:71554505-72561055 -Oz | \
    bcftools reheader -s $REHEADER \
      -o $FILT

bcftools index -t $FILT
bcftools index -n $FILT

## PHASE
# even though the data is already phased, we will phase it with the ref panel
# for consistency and reproducibility

eagle \
      --vcfTarget $FILT \
      --vcfRef $REF.bcf.gz \
      --geneticMapFile $MAP \
      --vcfOutFormat z --outPrefix $PHASED \
      --allowRefAltSwap \
      --numThreads 12

bcftools index -t $PHASED.vcf.gz

echo Finished phasing

## IMPUTE

minimac4 \
  ${REF}.msav \
  $PHASED.vcf.gz \
  --output $IMPUTED.vcf.gz \
  --format GT,DS \
  --threads 10 \
  --chunk 100000000

bcftools index -t $IMPUTED.vcf.gz

echo Finished imputation

bcftools view -r chr16:72057479 $IMPUTED.vcf.gz | grep -v "##" | cut -f1-8

echo Finished script