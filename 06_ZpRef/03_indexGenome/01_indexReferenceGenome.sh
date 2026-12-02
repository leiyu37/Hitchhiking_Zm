#!/bin/bash

cd /mnt/see/home/see000/projects/KoreaZm_final_ZpRef/00_genome

/mnt/see/home/see000/tools/bwa/bwa-0.7.19/bwa index -p Zp Zpac1022-Sio2.v1.genome.fasta

conda activate samtools
samtools faidx Zpac1022-Sio2.v1.genome.fasta
conda deactivate

/mnt/see/home/see000/tools/gatk4620/gatk-4.6.2.0/gatk --java-options "-Xmx96G" CreateSequenceDictionary -R Zpac1022-Sio2.v1.genome.fasta
