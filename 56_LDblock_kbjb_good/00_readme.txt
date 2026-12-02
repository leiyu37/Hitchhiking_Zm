/mnt/see/home/see000/projects/KoreaZm_final/12_tajimasD_jbkb/03_noMissing.recode.vcf

plink --vcf 03_targetSNP.recode.vcf \
      --double-id \
      --allow-extra-chr \
      --set-missing-var-ids @:# \
      --make-bed \
      --out mydata

plink --bfile mydata \
      --r2 \
      --ld-window 1000 \
      --ld-window-kb 1000 \
      --ld-window-r2 0 \
      --out ld_results
