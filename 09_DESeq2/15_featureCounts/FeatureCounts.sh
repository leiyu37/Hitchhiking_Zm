#!/bin/bash
/mnt/see/home/see000/tools/subreads/subread-2.1.1-Linux-x86_64/bin/featureCounts -p -B -C \
-T 8 -t exon -g gene_id -s 0 -a /mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/10_gtf/file.gtf \
-o counts.txt \
/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/12_starAll/A01_Aligned.sortedByCoord.out.bam \
/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/12_starAll/A02_Aligned.sortedByCoord.out.bam \
/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/12_starAll/A03_Aligned.sortedByCoord.out.bam \
/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/12_starAll/A04_Aligned.sortedByCoord.out.bam \
/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/12_starAll/A05_Aligned.sortedByCoord.out.bam \
/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/12_starAll/A06_Aligned.sortedByCoord.out.bam \
/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/12_starAll/A07_Aligned.sortedByCoord.out.bam \
/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/12_starAll/A08_Aligned.sortedByCoord.out.bam \
/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/12_starAll/A09_Aligned.sortedByCoord.out.bam \
/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/12_starAll/A10_Aligned.sortedByCoord.out.bam \
/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/12_starAll/A11_Aligned.sortedByCoord.out.bam \
/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/12_starAll/P01_Aligned.sortedByCoord.out.bam \
/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/12_starAll/P02_Aligned.sortedByCoord.out.bam \
/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/12_starAll/P03_Aligned.sortedByCoord.out.bam \
/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/12_starAll/P04_Aligned.sortedByCoord.out.bam \
/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/12_starAll/P05_Aligned.sortedByCoord.out.bam \
/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/12_starAll/P06_Aligned.sortedByCoord.out.bam \
/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/12_starAll/P07_Aligned.sortedByCoord.out.bam \
/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/12_starAll/P08_Aligned.sortedByCoord.out.bam \
/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/12_starAll/P09_Aligned.sortedByCoord.out.bam \
/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/12_starAll/P10_Aligned.sortedByCoord.out.bam
