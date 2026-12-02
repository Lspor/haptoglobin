#!/bin/bash

set -veuo pipefail

## AUTHOR: LAUREN SPOR
## DATE Created: May 19, 2026


# Perform LOO imputation 
# Pull the ID we're imputing from the loo_ref.sh script
ID=$1
echo $ID

# Next, create a folder
mkdir -p loo/$ID/array


ARY_PLNK=../hp/impute/sam_affy3119/array_3119_hg38_16
TARGET=loo/$ID/array/plink_$ID
ID_FILE=loo/$ID/array/id.txt
REF=loo/$ID/ref/loo_ref_${ID}_phased
HARM=loo/$ID/array/harmonized_$ID
RENAME=~/imputation/sv_snv/05_fix_allele/rename_chr.txt
FASTA=~/imputation/sv_snv/05_fix_allele/hg38_fasta/chr16.fa
MAP=~/imputation/sv_snv/02_phase_reference/genetic_map_hg38_withX.txt.gz
PHASE=loo/$ID/array/phased_$ID
IMPUTE=loo/$ID/array/imputed_$ID

echo 0 $ID > $ID_FILE

# using the affymetrix array data:
## extract only the LOO participant & SNVs in the HP region

plink --bfile $ARY_PLNK \
    --keep $ID_FILE \
    --chr 16 \
    --from-bp 71554505 \
    --to-bp 72561055 \
    --make-bed --out $TARGET
    
echo Finished splitting plink file 

# harmonize Affy array data with the ref panel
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

echo "Finished genotype harmonizer"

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
## Eagle v2.4.1 user manual: https://alkesgroup.broadinstitute.org/Eagle/
## genetic map file pulled from https://alkesgroup.broadinstitute.org/Eagle/downloads/tables/

eagle \
      --vcfTarget $HARM.vcf.gz \
      --vcfRef $REF.bcf.gz \
      --geneticMapFile $MAP \
      --vcfOutFormat z --outPrefix $PHASE \
      --allowRefAltSwap \
      --numThreads 12
      
bcftools index -t $PHASE.vcf.gz
bcftools index -n $PHASE.vcf.gz
      
echo Completed phasing 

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

echo Finished imputation

bcftools view -r chr16:72057479 $IMPUTE.vcf.gz | grep -v "##" 

