#!/usr/bin/env python3

f_out = open("01_combine.txt", "w")
f_out.write("X1\tX2\tNSH\tSHX1\tSHX2\tSH\n")

f_in = open("/Users/lyu/Zm/KoreaZm_final/05_sh/output_list.txt")
for line in f_in.readlines():
    if "_SH.txt" in line:
        path = "/Users/lyu/Zm/KoreaZm_final/05_sh/output/" + line.strip()

        f_sh = open(path)
        for l in f_sh.readlines():
            if not l.startswith("X1"):
                f_out.write(l)
                break
        f_sh.close()
f_in.close()
f_out.close()
