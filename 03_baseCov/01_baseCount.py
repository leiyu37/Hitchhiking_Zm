#!/usr/bin/env python3
import subprocess
import os
temp = os.getcwd()

in_path = "./dataid_path.txt"

f_bash = open("baseCount.sh", "w")
f_bash.write("#!/bin/bash\n\n")
f_bash.write("cd {}\n\n".format(temp))
f_bash.write("touch baseCount.txt\n\n")

f_in = open(in_path)
for line in f_in.readlines():
    columns = line.split()
    dataid = columns[0]
    path01 = "/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/20_data/dna_data_clean/{}_bbduk_1.fq.gz".format(dataid)
    path02 = "/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/20_data/dna_data_clean/{}_bbduk_2.fq.gz".format(dataid)

    cmd = "echo {} >>baseCount.txt\n".format(dataid)
    f_bash.write(cmd)

    cmd = "echo {} >>baseCount.txt\n".format(path01)
    f_bash.write(cmd)

    cmd = "zcat {} | paste - - - - | cut -f2 | tr -d \'\\n\' | wc -c >>baseCount.txt\n".format(path01)
    f_bash.write(cmd)

    cmd = "echo {} >>baseCount.txt\n".format(path02)
    f_bash.write(cmd)

    cmd = "zcat {} | paste - - - - | cut -f2 | tr -d \'\\n\' | wc -c >>baseCount.txt\n\n".format(path02)
    f_bash.write(cmd)
f_in.close()
f_bash.close()
