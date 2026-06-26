#!/bin/bash


cd /mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/51_extractKorea

conda activate vcftools

vcftools --vcf /mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/50_global/05_filter/08_mac1.recode.vcf \
--recode \
--recode-INFO-all \
--out 01_rmS \
--keep ./sample_list.txt

vcftools --vcf ./01_rmS.recode.vcf \
--mac 1 \
--recode \
--recode-INFO-all \
--out 02_mac1

vcftools --vcf ./02_mac1.recode.vcf --max-missing 1.0 --recode-INFO-all --recode --out 03_noMissing

echo "Done!"
