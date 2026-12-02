#!/bin/bash

#SBATCH --array=3-99%20

set -veuo pipefail

## AUTHOR: LAUREN SPOR
## DATE Created: May 19, 2026

# First, pull the ID to leave out

ID=$(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR==n' aux/hp_sam99.ids)
echo $ID

# Next, create a folder
mkdir -p loo/$ID
mkdir -p loo/$ID/ref



# Create new reference panel
## Here, we need to not only remove the ID from the ref panel
## We also need to refilter MAF!=0 and phase again

REF_ORIG=genomes/ref_panel/sam_1kg.bcf.gz
REF_LOO=loo/$ID/ref/loo_ref_$ID

bcftools view $REF_ORIG \
    -s ^$ID -Ou | \
    bcftools +fill-tags - -Ou \
      -- -t MAF | \
    bcftools view -i 'MAF!=0' \
    -Ob -o $REF_LOO.bcf.gz --write-index=csi
    
bcftools query -l $REF_LOO.bcf.gz | wc -l
bcftools query -f '%POS\n' $REF_LOO.bcf.gz | wc -l

MAP=~/imputation/sv_snv/02_phase_reference/genetic_map_hg38_withX.txt.gz
RENAME=~/imputation/sv_snv/02_phase_reference/rename_chr.txt
REF_LOO_PHASED=${REF_LOO}_phased

# phase data
eagle --vcf $REF_LOO.bcf.gz \
      --geneticMapFile $MAP \
      --vcfOutFormat z --outPrefix $REF_LOO_PHASED \
      --numThreads 12

bcftools index -t $REF_LOO_PHASED.vcf.gz

echo Finished phasing

# compress VCF file to minimac .msav format
minimac4 \
  --compress-reference \
  $REF_LOO_PHASED.vcf.gz > $REF_LOO_PHASED.msav

echo Finished minimac compression chromosome 16

# create alt bcf.gz version for faster phasing with target file

bcftools view $REF_LOO_PHASED.vcf.gz \
    -Ob -o $REF_LOO_PHASED.bcf.gz \
    --write-index=csi

echo Finished creating bcf.gz version

# create alt version for plink
## removes the "chr" prefix in the 1st column

bcftools annotate $REF_LOO_PHASED.vcf.gz \
    --rename-chrs $RENAME \
    -Oz -o ${REF_LOO_PHASED}_no_prefix.vcf.gz \
    --write-index=tbi

echo "Finished creating PLINK-compatible vcf file"

echo Done creating reference panel files


## Execute imputation scripts
sbatch 04_loo_imp_wgs.sh $ID
sbatch 05_loo_imp_array.sh $ID
