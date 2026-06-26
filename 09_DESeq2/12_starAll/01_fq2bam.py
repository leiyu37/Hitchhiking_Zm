#!/usr/bin/env python3
import subprocess
import os
temp = os.getcwd()

in_path = "fq_list.txt"

dataid_paths_dict = {}

f_in = open(in_path)
for line in f_in.readlines():
    dataid = line.split("/")[-1].split("_bbduk")[0]
    if dataid in dataid_paths_dict.keys():
        dataid_paths_dict[dataid].append(line.strip())
    else:
        dataid_paths_dict[dataid] = []
        dataid_paths_dict[dataid].append(line.strip())
f_in.close()

f_in = open(in_path)

for sample in dataid_paths_dict.keys():

    f_bash = open("{}.sh".format(sample), "w")
    f_bash.write("#!/bin/bash\n\n")
    
    f_bash.write("cd {}\n\n".format(temp))

    f_bash.write("GENOME_INDEX=\"/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/10_gtf\"\n")
    f_bash.write("FASTQ_R1=\"{}\"\n".format(dataid_paths_dict[sample][0]))
    f_bash.write("FASTQ_R2=\"{}\"\n".format(dataid_paths_dict[sample][1]))
    f_bash.write("PREFIX=\"{}_\"\n".format(sample))
    f_bash.write("THREADS=8\n\n")


    f_bash.write("/mnt/see/home/see000/tools/star/STAR-2.7.11b/bin/Linux_x86_64/STAR \\\n")
    f_bash.write("--genomeDir $GENOME_INDEX \\\n")
    f_bash.write("--readFilesIn $FASTQ_R1 $FASTQ_R2 \\\n")
    f_bash.write("--readFilesCommand zcat \\\n")
    f_bash.write("--runThreadN $THREADS \\\n")
    f_bash.write("--outFileNamePrefix $PREFIX \\\n")
    f_bash.write("--outSAMtype BAM SortedByCoordinate \\\n")
    f_bash.write("--outSAMattributes Standard \\\n")
    f_bash.write("--quantMode GeneCounts\n\n")

    f_bash.write("samtools index {}_Aligned.sortedByCoord.out.bam\n".format(sample))

    f_bash.write("echo \'Done!\'\n\n")
    f_bash.close()

f_in.close()
