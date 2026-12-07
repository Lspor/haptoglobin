# Haptoglobin
Haptoglobin structural variant reference panel and imputation pipeline.

Preprint available on medRxiv soon.

## Copyright information
Copyright 2026, University of Pittsburgh. All Rights Reserved. License: [GPL-2](https://www.gnu.org/licenses/old-licenses/gpl-2.0.en.html)

## Directory
```
haptoglobin
├── Association
│   ├── 01_association.Rmd
│   ├── 02_lmm.sh
│   ├── 03_lmm.R
│   ├── 04_glmm.sh
│   └── 05_glmm.R
├── HP-1000G
│   ├── 01_hp_1000G.Rmd
│   ├── 02_create_ref_panel.sh
│   ├── 03_impute_wgs.sh
│   └── 04_impute_affy_1285.sh
├── HP-SAM-1000G
│   ├── 01_hp_sam_1000G.Rmd
│   ├── 02_create_sam_ref_panel.sh
│   ├── 03_impute_wgs1186.sh
│   ├── 04_impute_array1834.sh
│   ├── 05_merge.sh
│   ├── 06_loo_ref.sh
│   ├── 07_loo_imp_wgs.sh
│   └── 08_loo_imp_array.sh
├── LICENSE
└── README.md
```

## Necessary Software
- [Slurm](https://slurm.schedmd.com/documentation.html)
- [BCFtools](https://samtools.github.io/bcftools/bcftools.html)
- [PLINK v1.9](https://www.cog-genomics.org/plink/1.9/)
- [Eagle v2.4.1](https://alkesgroup.broadinstitute.org/Eagle/)
- [Minimac v4.1.6](https://github.com/statgen/Minimac4)
- [GenotypeHarmonizer v1.4.28](https://github.com/molgenis/systemsgenetics/wiki/Genotype-Harmonizer)

## Data

Upon publication, the HP-SAM-1000G panel will be made available on dbGaP.

### Genomes
WGS data for 1,285 Samoans is available on [dbGaP](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs000972.v6.p1).
Array and phenotype data for 3,119 Samoans is also available on [dbGaP](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs000914.v1.p1).

HP genotypes for 1000G participants are publicly available in the supplementary materials of a [Boettger et al. (2016) article](https://doi.org/10.1038/ng.3510). 
Freeze 9b WGS for 1000G participants are available through TOPMed.

### Auxilliary Files
Pull the hg38 genetic map from [Eagle](https://alkesgroup.broadinstitute.org/Eagle/downloads/tables/) and the [UCSC chr16 fasta file](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/).

## Acknowledgements
We would like to thank the Samoan participants for their participation in this research and the Samoan government for their support. This research was funded by National Institute of Health grants R01HL093093 (PI McGarvey) and R01HL133040 (PI Minster). Molecular data was created by TOPMed, supported by the NHLBI.
