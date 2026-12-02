#!/bin/bash

cd /mnt/see/home/see000/projects/KoreaZm_final/06_uniqueGenets


vcftools --vcf /mnt/see/home/see000/projects/KoreaZm_final/04_filter/07_HQSNP.recode.vcf \
--recode \
--recode-INFO-all \
--out 01_rmS \
--remove ./redundant_list.txt

vcftools --vcf ./01_rmS.recode.vcf \
--mac 1 \
--recode \
--recode-INFO-all \
--out 02_mac1

vcftools --vcf ./02_mac1.recode.vcf --max-missing 1.0 --recode-INFO-all --recode --out 03_noMissing
