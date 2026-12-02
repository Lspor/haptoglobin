#!/bin/bash

set -veuo pipefail

## AUTHOR: LAUREN SPOR
## DATE CREATED: May 18, 2026


WGS_SAM=~/imputation/snv/wgs/autosomes/chr16.refpanel.vcf.gz
IDS_SAM=aux/sample.ids
REHEADER=aux/reheader.ids
HP_SAM=genomes/hp_sam99.vcf.gz
INT_SAM=genomes/ref_panel/sam99_int.vcf.gz
INT2_SAM=genomes/ref_panel/sam99_noHP.vcf.gz
REF_SAM=genomes/ref_panel/sam99.vcf.gz

# Format Samoan Genotypes
## subset to 99 Samoans with HP genotypes (rename later bc indexing is time intensive)
## extract HP region from Samoan SNV file
## concat with HP variant, then sort (needs index -> sep step)

bcftools view $WGS_SAM \
    -S $IDS_SAM \
    -r chr16:71554505-72561055 \
    -Oz -o $INT_SAM --write-index=tbi

bcftools reheader $INT_SAM \
  -s $REHEADER -o $INT2_SAM

bcftools index -t $INT2_SAM

bcftools concat -a $INT2_SAM $HP_SAM -Ou | \
  bcftools sort \
        --temp-dir ~/archive/tmp \
    -Oz -o $REF_SAM --write-index=tbi

bcftools index -n $REF_SAM
rm $INT_SAM*

# Format 1000G Genotypes
## We previously created a HP VCF file using data from Boettger et al
## Now, we will merge the HP genotypes with surrounding HP data from freeze 9b
## to create a reference panel

WGS_1KG=/home/shared_data/samoa/wgs/extracted_freeze_9b/phased/1000G_freeze.9b.chr16.pass_only.phased.bcf
IDS_1KG=../hp/aux/mutual_1KG.ids
HP_1KG=../hp/genomes/hp_filt.vcf.gz
REF_1KG_INT=genomes/ref_panel/kg366_int.vcf.gz
REF_1KG=genomes/ref_panel/kg366.vcf.gz

## Filter for mutual participants
## For freeze 9b, pull chr16 region of interest (500kb upstream and downstream)
## Concat HP variant, then sort
bcftools view $WGS_1KG \
    -S $IDS_1KG \
    -r chr16:71554505-72561055 \
    -Oz -o $REF_1KG_INT --write-index=tbi

bcftools concat -a $REF_1KG_INT $HP_1KG -Ou | \
  bcftools sort --temp-dir ~/archive/tmp \
    -Oz -o $REF_1KG --write-index=tbi

bcftools index -n $REF_1KG
rm $REF_1KG_INT*


# Merge ref panel data
## merge Samoan & 1KG genotypes
## then remove monomorphic variants
REF_ALL=genomes/ref_panel/sam_1kg

bcftools merge \
    $REF_SAM $REF_1KG -Ou | \
    bcftools +fill-tags - -Ou \
      -- -t AF,MAF,AC,AC_Hom,AC_Het,NS | \
    bcftools view -i 'MAF!=0' \
    -Oz -o $REF_ALL.vcf.gz --write-index=tbi

bcftools query -l $REF_ALL.vcf.gz | wc -l
bcftools index -n $REF_ALL.vcf.gz

# create bcf version for faster phasing
bcftools view $REF_ALL.vcf.gz -Ob -o $REF_ALL.bcf.gz \
    --write-index=csi


MAP=~/imputation/sv_snv/02_phase_reference/genetic_map_hg38_withX.txt.gz
RENAME=~/imputation/sv_snv/02_phase_reference/rename_chr.txt
REF_ALL_PHASED=genomes/ref_panel/sam_1kg_phased

# phase data
eagle --vcf $REF_ALL.bcf.gz \
      --geneticMapFile $MAP \
      --vcfOutFormat z --outPrefix $REF_ALL_PHASED \
      --numThreads 12

bcftools index -t $REF_ALL_PHASED.vcf.gz

echo Finished phasing

# compress VCF file to minimac .msav format
minimac4 \
  --compress-reference \
  $REF_ALL_PHASED.vcf.gz > $REF_ALL_PHASED.msav

echo Finished minimac compression chromosome 16

# create alt bcf.gz version for faster phasing with target file

bcftools view $REF_ALL_PHASED.vcf.gz \
    -Ob -o $REF_ALL_PHASED.bcf.gz \
    --write-index=csi

echo Finished creating bcf.gz version

# create alt version for plink
## removes the "chr" prefix in the 1st column

bcftools annotate $REF_ALL_PHASED.vcf.gz \
    --rename-chrs $RENAME \
    -Oz -o ${REF_ALL_PHASED}_no_prefix.vcf.gz \
    --write-index=tbi

echo "Finished creating PLINK-compatible vcf file"

echo Done