#!/bin/bash

cd /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/06_geno

/mnt/see/home/see000/tools/gatk4620/gatk-4.6.2.0/gatk --java-options "-Xmx300G" CombineGVCFs -R /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/00_genome/Zpac1022-Sio2.v1.genome.fasta \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm02.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm03.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm06.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm07.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm09.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm12.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm13.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm14.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm15.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm16.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm17.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm19.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm20.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm23.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm24.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm25.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm27.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm32.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm37.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm38.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm39.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm41.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm42.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm45.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm47.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm48.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm51.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm60.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm66.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm69.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm72.g.vcf.gz \
--variant /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/05_fq2hap/00_haps/QDBZm74.g.vcf.gz \
-O 01_merge.g.vcf.gz 2>err.txt

/mnt/see/home/see000/tools/gatk4620/gatk-4.6.2.0/gatk --java-options "-Xmx80G" GenotypeGVCFs -R /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/00_genome/Zpac1022-Sio2.v1.genome.fasta -V ./01_merge.g.vcf.gz -O ./02_Zm.vcf.gz

/mnt/see/home/see000/tools/gatk4620/gatk-4.6.2.0/gatk --java-options "-Xmx96G" VariantsToTable \
-R /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/00_genome/Zpac1022-Sio2.v1.genome.fasta \
-V ./02_Zm.vcf.gz \
-O ./01_Rtable.txt \
-F CHROM -F POS -F FILTER -F QD -F MQ -F FS -F SOR -F MQRankSum -F ReadPosRankSum -F DP

chmod 700 RtablePlots.r
./RtablePlots.r
