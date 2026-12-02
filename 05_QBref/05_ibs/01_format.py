#!/usr/bin/env python3
in_path = "01_raw.txt"

i_sample_dict = {}

f_in = open(in_path)
f_out = open("02_distanceMatrix.txt", "w")
for line in f_in.readlines():
    if line.startswith("S"):
        columns = line.split()
        for i in range(1, len(columns)):
            i_sample_dict[i] = columns[i]
    else:
        columns = line.split()
        if len(columns) > 1:
            for i in range(1, len(columns)):
                f_out.write("{}\t{}\t{}\n".format(columns[0], i_sample_dict[i], columns[i]))

f_in.close()
f_out.close()
