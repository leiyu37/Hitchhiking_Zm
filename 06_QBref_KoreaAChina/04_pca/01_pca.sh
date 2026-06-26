#!/bin/bash

$HOME/tools/plink/plink --vcf /mnt/see/home/see000/projects/KoreaZm_refQD_v3/03_inversionTree/03_targetSNP.recode.vcf --double-id --allow-extra-chr --set-missing-var-ids @:# \
--make-bed --pca --out pca
echo "Done!"
