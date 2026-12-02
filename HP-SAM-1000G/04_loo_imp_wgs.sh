#!/bin/bash

set -veuo pipefail

## AUTHOR: LAUREN SPOR
## DATE Created: May 19, 2026


# Perform LOO imputation 
# Pull the ID we're imputing from the loo_ref.sh script
ID=$1
echo $ID

# Next, create a folder
mkdir -p loo/$ID/wgs


REF=loo/$ID/ref/loo_ref_${ID}_phased
WGS=genomes/ref_panel/sam99_noHP.vcf.gz
INT=loo/$ID/wgs/sample.vcf.gz
PHASE=loo/$ID/wgs/sample_phased
MAP=~/imputation/sv_snv/02_phase_reference/genetic_map_hg38_withX.txt.gz
IMP=loo/$ID/wgs/imputed_$ID

# this file is an intermediate file in my ref panel creation
# so it is harmonized and filtered to the region
# it uses subject ids instead of sample ids
# it was phased previously but we'll phase it again separately
bcftools view $WGS \
    -s $ID \
    -Oz -o $INT --write-index=tbi

bcftools index -n $INT

eagle \
      --vcfTarget $INT \
      --vcfRef $REF.bcf.gz \
      --geneticMapFile $MAP \
      --vcfOutFormat z --outPrefix $PHASE \
      --allowRefAltSwap \
      --numThreads 12

bcftools index -t $PHASE.vcf.gz

minimac4 \
  ${REF}.msav \
  $PHASE.vcf.gz \
  --output $IMP.vcf.gz \
  --format GT,DS \
  --threads 10 \
  --chunk 100000000

bcftools index -t $IMP.vcf.gz

bcftools view -r chr16:72057479 $IMP.vcf.gz | grep -v "##"

rm $INT* $PHASE*

echo "Finished imputation on WGS data for $ID"
