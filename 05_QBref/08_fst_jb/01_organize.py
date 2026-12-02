#!/usr/bin/env python3
clock = 0

f_in = open("./output_prefix.weir.fst")
f_out = open("output_prefix.txt", "w")
for line in f_in.readlines():
    if line.startswith("CHROM"):
        f_out.write("NUM\t{}".format(line))
    elif line.startswith("chr0"):
        columns = line.split()
        if "nan" not in columns[2]:
            clock += 1
            f_out.write("{}\t{}".format(clock, line))
f_in.close()
f_out.close()
