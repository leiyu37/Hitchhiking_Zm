#!/usr/bin/env python3

clock = 0

f_in = open("output_prefix.Tajima.D")
f_out = open("Rinput.txt", "w")

for line in f_in.readlines():
    if line.startswith("CHROM"):
        f_out.write("NUM\t" + line)
    else:
        if "nan" not in line:
            clock += 1
            f_out.write("{}\t{}".format(clock, line))

f_in.close()
f_out.close()
