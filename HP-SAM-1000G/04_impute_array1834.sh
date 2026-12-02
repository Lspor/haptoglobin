#!/bin/bash

set -veuo pipefail

## AUTHOR: LAUREN SPOR
## DATE RAN: June 9, 2026

# impute genotypes into 1834 Samoans with only array data


## GenotypeHarmonizer GitHub & Documentation: https://github.com/molgenis/systemsgenetics/wiki/Genotype-Harmonizer
## GenotypeHarmonizer Article: https://bmcresnotes.biomedcentral.com/articles/10.1186/1756-0500-7-901
## MAF Align chosen using exact binomial test for 99% CI
## https://mynotebook.labarchives.com/share/Samoa%2520Notebook/NTQ3LjMwMDAwMDAwMDAwMDF8MjAwODkxLzQyMS0zNjEzL1RyZWVOb2RlLzIyMzAzMjQ5Njl8MTM4OS4z

CHR=16
ALL_CHR=/home/jnc35/affy_genotyped_data/hg38/hg38-with-rs373863828/samoa-hg38
IDS=../hp/aux/wgs_1285.ids
REGION=../hp/aux/affy_plink_region.txt

FOLDER=impute/array1834
TARGET=$FOLDER/array
REF=genomes/ref_panel/sam_1kg_phased
HARM=$FOLDER/harmonized

RENAME=~/imputation/sv_snv/05_fix_allele/rename_chr.txt
FASTA=~/imputation/sv_snv/05_fix_allele/hg38_fasta/chr${CHR}.fa
MAP=~/imputation/sv_snv/02_phase_reference/genetic_map_hg38_withX.txt.gz

PHASE=$FOLDER/phased
IMPUTE=$FOLDER/imputed

# using the 2010 Affymetrix array data:
## extract imputation range
## extract only the 1834 Samoans that do not have WGS

plink --bfile $ALL_CHR \
    --chr $CHR \
    --extract range $REGION \
    --remove $IDS \
    --make-bed --out $TARGET
    
echo Finished splitting plink file

# harmonize Affy array data with 1000G long-read data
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

echo "Finished harmonizing array data with HP-SAM-1000G panel"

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

bcftools view -r chr16:72057479 $IMPUTE.vcf.gz | grep -v "##" | cut -f1-8

echo Finished script