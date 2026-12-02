#!/bin/bash

set -veuo pipefail

## AUTHOR: LAUREN SPOR
## DATE RAN: June 9, 2026

## Goal: merge imputed participants together, then with HP-typed participants
## We will use this data for association testing later.

WGS=impute/wgs1186/wgs_imputed.vcf.gz
ARRAY=impute/array1834/imputed.vcf.gz
IMPUTED=impute/merge/wgs_array3020.vcf.gz

# merge the imputed data
bcftools merge \
    $WGS $ARRAY -Ou | \
    bcftools +fill-tags - -Oz -o $IMPUTED --write-index=tbi \
      -- -t AF,MAF,AC,AC_Hom,AC_Het,NS 
     
# see imputed HP AF
bcftools view -r chr16:72057479 $IMPUTED | grep -v "##" | cut -f1-8


# merge imputed data with typed data
# need to extract just the Samoans from the ref panel

REF=genomes/ref_panel/sam_1kg_phased.vcf.gz
IDS_SAM=aux/hp_sam99.ids
INT=impute/merge/pcr99.vcf.gz
ALL=impute/merge/all.vcf.gz

bcftools view $REF \
    -S $IDS_SAM \
    -Oz -o $INT --write-index=tbi
    
bcftools merge $INT $IMPUTED -Ou | \
    bcftools +fill-tags - -Oz -o $ALL --write-index=tbi \
      -- -t AF,MAF,AC,AC_Hom,AC_Het,NS
        

# see the overall HP2 AF
bcftools view -r chr16:72057479 $ALL | grep -v "##" | cut -f1-8
