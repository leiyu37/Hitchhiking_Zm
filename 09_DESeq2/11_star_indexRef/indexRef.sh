#!/bin/bash

/mnt/see/home/see000/tools/star/STAR-2.7.11b/bin/Linux_x86_64/STAR \
--runMode genomeGenerate \
--genomeDir /mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/10_gtf \
--genomeFastaFiles /mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/10_gtf/hap1.main.SM.fa \
--sjdbGTFfile /mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/10_gtf/file.gtf \
--sjdbOverhang 149 \
--runThreadN 8 \
--genomeSAindexNbases 12
