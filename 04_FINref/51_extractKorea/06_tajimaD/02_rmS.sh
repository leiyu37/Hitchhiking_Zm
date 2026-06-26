#!/bin/bash

#vcftools --vcf /mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/51_extractKorea/01_rmS.recode.vcf \
#--recode \
#--recode-INFO-all \
#--out 01_rmS \
#--keep ./inv_11_k.txt
#
#vcftools --vcf ./01_rmS.recode.vcf \
#--mac 1 \
#--recode \
#--recode-INFO-all \
#--out 02_mac1
#
#chmod 700 01_writebed.py
#./01_writebed.py

bedtools intersect -a Chr02_target.bed -b ./02_mac1.recode.vcf -wo >02_intersect.txt

cat 02_intersect.txt | awk '{print $4 "\t" $5}' >03_pos.txt

vcftools --vcf ./02_mac1.recode.vcf  \
--positions  03_pos.txt \
--recode \
--recode-INFO-all \
--out 04_targetSNP

vcftools --vcf ./04_targetSNP.recode.vcf --max-missing 0.9 --recode-INFO-all --recode --out 09_lowMissing

vcftools --vcf ./09_lowMissing.recode.vcf --TajimaD 10000 --out output_prefix
