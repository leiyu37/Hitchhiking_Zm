#!/bin/bash

vcftools --vcf /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/07_filter/07_HQSNP.recode.vcf \
--recode \
--recode-INFO-all \
--out 01_rmS \
--keep ./invA.txt

chmod 700 ./01_writebed.py
./01_writebed.py

bedtools intersect -a ./target.bed -b ./01_rmS.recode.vcf -wo >02_intersect.txt

cat 02_intersect.txt | awk '{print $4 "\t" $5}' >03_pos.txt

vcftools --vcf ./01_rmS.recode.vcf  \
--positions  03_pos.txt \
--recode \
--recode-INFO-all \
--out 04_targetSNP

chmod 700 allALT_pos.py
./allALT_pos.py

vcftools --vcf ./04_targetSNP.recode.vcf  \
--positions  allALT_pos.txt \
--recode \
--recode-INFO-all \
--out 05_targetSNP

java -Xmx64g -jar /mnt/see/home/see000/tools/snpeff/snpEff/snpEff.jar Zp ./05_targetSNP.recode.vcf >ann_SNP.vcf
