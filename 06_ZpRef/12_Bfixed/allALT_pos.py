#!/usr/bin/env python3

vcf_path = "./04_targetSNP.recode.vcf"

f_out = open("allALT_pos.txt", "w")

f_in = open(vcf_path)
for line in f_in.readlines():
    if not line.startswith("#"):
        columns = line.split()
        n11 = 0
        n = 0
        for i in range(9, len(columns)):
            n += 1
            geno = columns[i][0] + columns[i][2]
            if geno == "11":
                n11 += 1
        if n11 == n and n > 5:
            f_out.write("{}\t{}\n".format(columns[0], columns[1]))

f_in.close()

f_out.close()
