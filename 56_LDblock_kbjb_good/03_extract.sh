#!/bin/bash

chmod 700 01_writebed.py
./01_writebed.py

bedtools intersect -a target.bed -b /mnt/see/home/see000/projects/KoreaZm_final/12_tajimasD_jbkb/03_noMissing.recode.vcf -wo >02_intersect.txt

cat 02_intersect.txt | awk '{print $4 "\t" $5}' >03_pos.txt

vcftools --vcf /mnt/see/home/see000/projects/KoreaZm_final/12_tajimasD_jbkb/03_noMissing.recode.vcf  \
--positions  03_pos.txt \
--recode \
--recode-INFO-all \
--out 03_targetSNP

echo "Done!"
