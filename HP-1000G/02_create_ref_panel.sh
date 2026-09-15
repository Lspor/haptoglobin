#!/bin/bash

set -veuo pipefail

## AUTHOR: LAUREN SPOR
## DATE CREATED: Dec 11, 2025
## UPDATED: Sep 15, 2026

## We previously created a HP VCF file using data from Boettger et al
## Now, we will merge the HP genotypes with surrounding WGS data from 
## TOPMed freeze 9b to create the HP-1000G reference panel

IDS=aux_files/mutual_1KG.ids
HP_ALL=genomes/hp.vcf
HP=genomes/hp_filt.vcf.gz
WGS_1KG=/home/shared_data/samoa/wgs/extracted_freeze_9b/phased/1000G_freeze.9b.chr16.pass_only.phased.bcf # must pull from TOPMed
WGS_1KG_FILT=genomes/unphased/wgs_1KG_filt.vcf.gz
WGS_1KG_HP=genomes/unphased/wgs_1KG_HP

## Download the map from https://alkesgroup.broadinstitute.org/Eagle/downloads/tables/
MAP=aux_files/genetic_map_hg38_withX.txt.gz
RENAME=aux_files/rename_chr.txt
WGS_1KG_HP_phased=genomes/phased/wgs_1KG_HP_phased

## Filter HP VCF for mutual IDs
bcftools view \
  -S $IDS \
  $HP_ALL \
  -Oz -o $HP --write-index=tbi

## For freeze 9b, pull chr16 region of interest (500kb upstream and downstream)
## Filter for mutual participants
## Calc MAF & then drop monomorphic variants
bcftools view \
  -S $IDS \
  -r chr16:71554505-72561055 \
  $WGS_1KG -Ou | \
    bcftools +fill-tags - -Ou \
      -- -t MAF | \
    bcftools view -i 'MAF!=0' \
    -Oz -o $WGS_1KG_FILT --write-index=tbi

## Concat HP variant
bcftools concat -a $WGS_1KG_FILT $HP -Ou | \
    bcftools sort --temp-dir ~/archive/tmp -Ou | \
    bcftools +fill-tags - -Oz -o $WGS_1KG_HP.vcf.gz --write-index=tbi \
    -- -t AF,MAF,AC,AC_Hom,AC_Het,NS
    
bcftools query -l $WGS_1KG_HP.vcf.gz | wc -l
bcftools query -f '%POS' $WGS_1KG_HP.vcf.gz | wc -l

# create bcf version for faster phasing
bcftools view $WGS_1KG_HP.vcf.gz -Ob -o $WGS_1KG_HP.bcf.gz \
    --write-index=csi
    
# phase data
eagle --vcf $WGS_1KG_HP.bcf.gz \
      --geneticMapFile $MAP \
      --vcfOutFormat z --outPrefix $WGS_1KG_HP_phased \
      --numThreads 12

bcftools index -t $WGS_1KG_HP_phased.vcf.gz

echo Finished phasing

# compress VCF file to minimac .msav format
minimac4 \
  --compress-reference \
  $WGS_1KG_HP_phased.vcf.gz > $WGS_1KG_HP_phased.msav

echo Finished minimac compression chromosome 16

# create alt bcf.gz version for faster phasing with target file

bcftools view $WGS_1KG_HP_phased.vcf.gz \
    -Ob -o $WGS_1KG_HP_phased.bcf.gz \
    --write-index=csi

echo Finished creating bcf.gz version 

# create alt version for plink
## removes the "chr" prefix in the 1st column

bcftools annotate $WGS_1KG_HP_phased.vcf.gz \
    --rename-chrs $RENAME \
    -Oz -o ${WGS_1KG_HP_phased}_no_prefix.vcf.gz \
    --write-index=tbi

echo "Finished creating PLINK-compatible vcf file"

echo Done
