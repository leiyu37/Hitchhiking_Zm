#!/bin/bash

cd /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/07_filter

/mnt/see/home/see000/tools/gatk4620/gatk-4.6.2.0/gatk --java-options "-Xmx96G" VariantFiltration \
-R /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/00_genome/Zpac1022-Sio2.v1.genome.fasta \
-V /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/06_geno/02_Zm.vcf.gz \
-O 03_markfilter.vcf.gz \
--filter-expression "QD < 10.0" \
--filter-name "QD_S" \
--filter-expression "FS > 60.0" \
--filter-name "FS_L" \
--filter-expression "SOR > 3.0" \
--filter-name "SOR_L" \
--filter-expression "MQ < 40.0" \
--filter-name "MQ_L" \
#--filter-expression "MQRankSum > 2.5" \
#--filter-name "MQRankSum_L" \
#--filter-expression "MQRankSum < -2.5" \
#--filter-name "MQRankSum_S" \
#--filter-expression "ReadPosRankSum > 2.5" \
#--filter-name "ReadPosRankSum_L" \
#--filter-expression "ReadPosRankSum < -2.5" \
#--filter-name "ReadPosRankSum_S" \
--filter-expression "DP > 4339.04" \
--filter-name "DP_L"

/mnt/see/home/see000/tools/gatk4620/gatk-4.6.2.0/gatk --java-options "-Xmx96G" SelectVariants \
-R /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/00_genome/Zpac1022-Sio2.v1.genome.fasta \
-V 03_markfilter.vcf.gz \
-O 04_rmfilter.vcf.gz \
--exclude-filtered true

/mnt/see/home/see000/tools/gatk4620/gatk-4.6.2.0/gatk --java-options "-Xmx96G" SelectVariants \
-R /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/00_genome/Zpac1022-Sio2.v1.genome.fasta \
-V 04_rmfilter.vcf.gz \
-O 06_snp.vcf \
--select-type-to-include SNP

vcftools --vcf ./06_snp.vcf --min-alleles 2 --max-alleles 2 --minGQ 30 --minDP 10 --recode-INFO-all --recode --out 07_HQSNP

vcftools --vcf ./07_HQSNP.recode.vcf \
--mac 1 \
--recode \
--recode-INFO-all \
--out 08_mac1

vcftools --vcf ./08_mac1.recode.vcf --max-missing 1.0 --recode-INFO-all --recode --out 09_noMissing
