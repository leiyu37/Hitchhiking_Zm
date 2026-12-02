#!/usr/bin/env python3
f_out = open("04_addGeno.txt", "w")

f_out.write("INV_Genotype\tSample\tF_het\n")

f_in = open("/Users/lyu/Zm/KoreaZm_final/10_inversionPCA/invA.txt")

for line in f_in.readlines():
    sample = line.strip()
    f_out.write("INV.AA\t")

    f_het = open("../individualHET.txt")
    for l in f_het.readlines():
        if l.split()[0] == sample:
            f_out.write(l)
            break
    f_het.close()

f_in.close()

f_in = open("/Users/lyu/Zm/KoreaZm_final/10_inversionPCA/invB.txt")

for line in f_in.readlines():
    sample = line.strip()
    f_out.write("INV.BB\t")

    f_het = open("../individualHET.txt")
    for l in f_het.readlines():
        if l.split()[0] == sample:
            f_out.write(l)
            break
    f_het.close()

f_in.close()

f_in = open("/Users/lyu/Zm/KoreaZm_final/10_inversionPCA/invHET.txt")

for line in f_in.readlines():
    sample = line.strip()
    f_out.write("INV.AB\t")

    f_het = open("../individualHET.txt")
    for l in f_het.readlines():
        if l.split()[0] == sample:
            f_out.write(l)
            break
    f_het.close()

f_in.close()


f_out.close()
