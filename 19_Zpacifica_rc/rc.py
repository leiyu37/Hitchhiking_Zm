#!/usr/bin/env python3
from Bio import SeqIO
fa_path = "/mnt/see/home/see000/projects/pacifica/Zpac1022-Sio1.v1.genome.fasta"

f_out = open("Zp_rc.fa", "w")
for seq_record in SeqIO.parse(fa_path, "fasta"):
    if seq_record.id == "ptg000003l":
        f_out.write(">{}\n".format(seq_record.id))
        f_out.write("{}\n".format(seq_record.seq.reverse_complement()))
    else:
        f_out.write(">{}\n".format(seq_record.id))
        f_out.write("{}\n".format(seq_record.seq))
f_out.close()
