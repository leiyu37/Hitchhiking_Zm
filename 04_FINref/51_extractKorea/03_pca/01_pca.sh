#!/bin/bash

cd /mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/51_extractKorea/03_pca

conda activate plink
plink --vcf /mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/51_extractKorea/02_inversionTree/03_targetSNP.recode.vcf --double-id --allow-extra-chr --set-missing-var-ids @:# \
--make-bed --pca --out pca
echo "Done!"
