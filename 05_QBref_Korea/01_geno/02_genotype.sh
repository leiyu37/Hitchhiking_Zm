#!/bin/bash

cd /mnt/see/home/see000/projects/KoreaZm_refQD_v2/01_geno

/mnt/see/home/see000/tools/gatk4620/gatk-4.6.2.0/gatk --java-options "-Xmx300G" CombineGVCFs -R /mnt/see/home/see000/projects/xiaomei_KoreaZm/00_HQZmGenome/hap1.main.SM.fa \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/06_fq2hap_resume/00_haps/KSAF13.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/06_fq2hap_resume/00_haps/KSAF14.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/06_fq2hap_resume/00_haps/KSAF15.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/06_fq2hap_resume/00_haps/KSAF17.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/06_fq2hap_resume/00_haps/KSAF19.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/06_fq2hap_resume/00_haps/KSAF2.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/06_fq2hap_resume/00_haps/KSAF21.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/06_fq2hap_resume/00_haps/KSAF22.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSAF10.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSAF11.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSAF12.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSAF16.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSAF18.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSAF20.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSAF23.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSAF3.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSAF4.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSAF5.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSAF6.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSAF7.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSAF8.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSAF9.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSPV10.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSPV11.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSPV12.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSPV13.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSPV14.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSPV15.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSPV16.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSPV17.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSPV18.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSPV19.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSPV1.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSPV20.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSPV2.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSPV3.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSPV4.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSPV5.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSPV6.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSPV7.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSPV8.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSPV9.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJAF10.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJAF11.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJAF12.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJAF13.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJAF14.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJAF15.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJAF16.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJAF17.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJAF18.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJAF19.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJAF1.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJAF20.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJAF21.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJAF22.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJAF23.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJAF24.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJAF2.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJAF3.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJAF4.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJAF5.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJAF6.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJAF7.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJAF8.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJAF9.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJPV10.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJPV11.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJPV12.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJPV13.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJPV14.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJPV15.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJPV17.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJPV18.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJPV19.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJPV1.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJPV20.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJPV2.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJPV3.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJPV4.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJPV5.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJPV6.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJPV7.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJPV8.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/MJPV9.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_refQD/04_fq2hap/00_haps/KSAF1.g.vcf.gz \
-O 01_merge.g.vcf.gz 2>err.txt

/mnt/see/home/see000/tools/gatk4620/gatk-4.6.2.0/gatk --java-options "-Xmx80G" GenotypeGVCFs -R /mnt/see/home/see000/projects/xiaomei_KoreaZm/00_HQZmGenome/hap1.main.SM.fa -V ./01_merge.g.vcf.gz -O ./02_Zm.vcf.gz

/mnt/see/home/see000/tools/gatk4620/gatk-4.6.2.0/gatk --java-options "-Xmx96G" VariantsToTable \
-R /mnt/see/home/see000/projects/xiaomei_KoreaZm/00_HQZmGenome/hap1.main.SM.fa \
-V ./02_Zm.vcf.gz \
-O ./01_Rtable.txt \
-F CHROM -F POS -F FILTER -F QD -F MQ -F FS -F SOR -F MQRankSum -F ReadPosRankSum -F DP

chmod 700 RtablePlots.r
./RtablePlots.r
