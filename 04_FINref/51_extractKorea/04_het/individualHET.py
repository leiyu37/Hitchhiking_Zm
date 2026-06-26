#!/usr/bin/env python3
vcf_path = "/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/51_extractKorea/02_inversionTree/03_targetSNP.recode.vcf"

i_sample_dict = {}
f_in = open(vcf_path)
for line in f_in.readlines():
    if line.startswith("#CHROM"):
        columns = line.split()
        for i in range(9, len(columns)):
            sample = columns[i]
            i_sample_dict[i] = sample
        break
f_in.close()

f_out = open("individualHET.txt", "w")
f_out.write("Sample\tF_het\n")
f_out.close()

n_sample = len(i_sample_dict.keys())

for i in range(9, n_sample + 9):
    n = 0
    n_het = 0
    f_in = open(vcf_path)
    for line in f_in.readlines():
        if not line.startswith("#"):
            columns = line.split()
            genotype = columns[i][0] + columns[i][2]
            if genotype in ["01", "10", "00", "11"]:
                n += 1
                if genotype in ["01", "10"]:
                    n_het += 1
    f_in.close()
    f_out = open("individualHET.txt", "a")
    f_het = n_het/n
    f_out.write("{}\t{}\n".format(i_sample_dict[i], f_het))
    f_out.close()
