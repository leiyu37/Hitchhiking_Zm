#!/usr/bin/env python3
import subprocess
import os
temp = os.getcwd()

in_path = "./name_path.txt"

dataid_path_dict = {}
f_in = open(in_path)
for line in f_in.readlines():
    columns = line.split()
    dataid_path_dict[columns[0]] = [columns[1], columns[2]]
f_in.close()

f_bash = open("bbduk.sh", "w")
f_bash.write("cd {}\n".format(temp))

for dataid in dataid_path_dict.keys():
    f_bash.write("/home/see/tools/bbduk/bbmap/bbduk.sh \\\n")
    f_bash.write("in1={} \\\n".format(dataid_path_dict[dataid][0]))
    f_bash.write("in2={} \\\n".format(dataid_path_dict[dataid][1]))
    f_bash.write("out1=/home/see/projects/xiaomei_KoreaZm/00_cleanData/{}_bbduk_1.fq.gz \\\n".format(dataid))
    f_bash.write("out2=/home/see/projects/xiaomei_KoreaZm/00_cleanData/{}_bbduk_2.fq.gz \\\n".format(dataid))

    f_bash.write("ref=/home/see/tools/bbduk/bbmap/resources/adapters.fa \\\n")
    f_bash.write("ktrim=r \\\n")
    f_bash.write("k=23 \\\n")
    f_bash.write("mink=11 \\\n")
    f_bash.write("hdist=1 \\\n")
    f_bash.write("tpe \\\n")
    f_bash.write("tbo \\\n")
    f_bash.write("qtrim=r \\\n")
    f_bash.write("trimq=20 \\\n")
    f_bash.write("maq=20 \\\n")
    f_bash.write("minlen=50\n\n\n")

f_bash.close()
