#!/bin/bash

set -veuo pipefail

## AUTHOR: LAUREN SPOR
## DATE RAN: May 27, 2026

# impute genotypes into 1285 Samoans using an array scaffold
# array data is available through dbGaP at phs000914.v1.p1
# wgs data is available through dbGaP at phs000972.v6.p1 (used to extract IDs in common)


## GenotypeHarmonizer GitHub & Documentation: https://github.com/molgenis/systemsgenetics/wiki/Genotype-Harmonizer
## GenotypeHarmonizer Article: https://bmcresnotes.biomedcentral.com/articles/10.1186/1756-0500-7-901
## MAF Align chosen using exact binomial test for 99% CI

## Eagle v2.4.1 user manual: https://alkesgroup.broadinstitute.org/Eagle/
## genetic map file pulled from https://alkesgroup.broadinstitute.org/Eagle/downloads/tables/

## UCSC fasta file pulled from: ftp://hgdownload.cse.ucsc.edu/goldenPath/hg38/chromosomes/chr16.fa.gz

CHR=16
ALL_CHR=/home/jnc35/affy_genotyped_data/hg38/hg38-with-rs373863828/samoa-hg38 # available on dbGaP
IDS=aux_files/wgs_1285.ids # created using file from dbGaP 
REGION=aux_files/affy_plink_region.txt
TARGET=impute/affy_1285/array_1285_hg38_${CHR}
REF=genomes/phased/wgs_1KG_HP_phased
HARM=impute/affy_1285/harmonized_1285_hg38_${CHR}
RENAME=aux_files/rename_chr_opp.txt
FASTA=aux_files/chr${CHR}.fa # download from link above
MAP=aux_files/genetic_map_hg38_withX.txt.gz # download from link above
PHASE=impute/affy_1285/phased_1285_hg38_${CHR}
IMPUTE=impute/affy_1285/imputed_1285_hg38_${CHR}
UPDATED=impute/affy_1285/imputed_updated_1285_hg38_${CHR}

# using the 2010 Affymetrix array data (dbGaP phs000914.v1.p1):
## extract imputation range
## extract only the 1285 Samoans that also have WGS

plink --bfile $ALL_CHR \
    --chr $CHR \
    --extract range $REGION \
    --keep $IDS \
    --make-bed --out $TARGET
    
echo Finished splitting plink file

# harmonize Affy array data with 1000G data
# use reference vcf file without "chr" prefix
# otherwise it will show no matches

GenotypeHarmonizer.sh \
  --input $TARGET \
  --inputType PLINK_BED \
  --ref ${REF}_no_prefix.vcf.gz \
  --refType VCF \
  --output $HARM \
  --outputType PLINK_BED \
  --update-id \
  --update-reference-allele \
  --mafAlign 0.45

echo "Finished harmonizing array data with HP-1000G panel"

# convert harmonized plink file to vcf
plink \
    --bfile $HARM \
    --recode vcf-iid bgz \
    --out ${HARM}_plink

# rename chr from "##" to "chr##"
# fix swapped alleles
bcftools annotate ${HARM}_plink.vcf.gz \
      --rename-chrs $RENAME -Ou | \
      bcftools +fixref \
          -Oz -o $HARM.vcf.gz \
          -- -f $FASTA -m flip-all

bcftools index -t $HARM.vcf.gz

echo Finished plink conversion to vcf

# Phase target

eagle \
      --vcfTarget $HARM.vcf.gz \
      --vcfRef $REF.bcf.gz \
      --geneticMapFile $MAP \
      --vcfOutFormat z --outPrefix $PHASE \
      --allowRefAltSwap \
      --numThreads 12
      
bcftools index -t $PHASE.vcf.gz
bcftools index -n $PHASE.vcf.gz
      
echo Completed phasing with HP-1000G panel

# impute
minimac4 \
  ${REF}.msav \
  $PHASE.vcf.gz \
  --output $IMPUTE.vcf.gz \
  --format GT,DS \
  --all-typed-sites \
  --threads 10 \
  --chunk 100000000

bcftools index -t $IMPUTE.vcf.gz
bcftools index -n $IMPUTE.vcf.gz

echo Finished imputation

# calculate allele freqs
bcftools +fill-tags $IMPUTE.vcf.gz -Oz -o $UPDATED.vcf.gz --write-index=tbi \
    -- -t AF,MAF,AC,NS

bcftools view -r chr16:72057479 $UPDATED.vcf.gz | grep -v "##" | cut -f1-8
      
echo Finished
