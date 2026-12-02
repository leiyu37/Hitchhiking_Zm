#!/usr/bin/env python3
import subprocess

a_list = []
f_in = open("./invA.txt")
for line in f_in.readlines():
    taxon = line.strip()
    a_list.append(taxon)
f_in.close()

b_list = []
f_in = open("./invB.txt")
for line in f_in.readlines():
    taxon = line.strip()
    b_list.append(taxon)
f_in.close()


vcf_path = "/mnt/see/home/see000/projects/KoreaZm_final/06_uniqueGenets/03_noMissing.recode.vcf"

cmd = "head -3000 {} >head.txt".format(vcf_path)
subprocess.call(cmd, shell = True)

sample_i_dict = {}
i_sample_dict = {}
f_in = open("./head.txt")
for line in f_in.readlines():
    if line.startswith("#CHROM"):
        columns = line.split()
        for i in range(9, len(columns)):
            sample_i_dict[columns[i]] = i
            i_sample_dict[i] = columns[i]
        break
f_in.close()

cmd = "rm ./head.txt"
subprocess.call(cmd, shell = True)

f_in = open(vcf_path)
f_out = open("fixedPOS.txt", "w")
f_out.write("CHROM\tPOS\tINV_A\tINV_B\tSameWithRef\n")
f_out.close()

for line in f_in.readlines():
    if not line.startswith("#"):
        a_set = set()
        a_genolist = []

        b_set = set()
        b_genolist = []

        columns = line.split()

        for i in range(9, len(columns)):
            geno = columns[i][0] + columns[i][2]
            if geno in ["01", "10", "00", "11"]:
                if i_sample_dict[i] in a_list:
                    a_set.add(geno)
                    a_genolist.append(geno)
                elif i_sample_dict[i] in b_list:
                    b_set.add(geno)
                    b_genolist.append(geno)
        if len(a_set) == 1 and len(b_set) == 1 and (a_set != {"01"}) and (a_set != {"10"}) and (b_set != {"10"}) and (b_set != {"01"}) and (a_set != b_set):
            f_out = open("fixedPOS.txt", "a")
            f_out.write("{}\t{}\t{}\t{}".format(columns[0], columns[1], a_genolist[0], b_genolist[0]))

            if a_genolist[0] == "00" and b_genolist[0] == "11":
                f_out.write("\tINV_A\n")
            elif a_genolist[0] == "11" and b_genolist[0] == "00":
                f_out.write("\tINV_B\n")
            else:
                print("Error!")
            f_out.close()

f_in.close()
f_out.close()
