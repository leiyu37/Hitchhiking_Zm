#!/usr/bin/env python3
#run_lostruct.R, summarize_run.Rmd, sample_info.tsv in the same directory
import subprocess
import os
temp = os.getcwd()

vcf_path = "/mnt/see/home/see000/projects/xiaomei_KoreaZm_refFIN_v3newnames/51_extractKorea/03_noMissing.recode.vcf"
ref_path = "/mnt/see/home/see000/ZmGenomeFin/Zostera_marina.mainGenome.fasta"
snpsize = 50
chrformat = "Chr0"

f_bash = open("run.sh", "w")
f_bash.write("#!/bin/bash\n\n")

cmd = "bgzip -c {} >{}.gz".format(vcf_path, vcf_path.split("/")[-1])
f_bash.write(cmd + "\n")

cmd = "bcftools index -t {}.gz".format(vcf_path.split("/")[-1])
f_bash.write(cmd + "\n\n")

cmd = "cat {} | awk \'/^>/ {{print $1}}\' | sort | uniq >chr_list.txt".format(ref_path)
subprocess.call(cmd, shell = True)

chr_list = []
f_chr = open("chr_list.txt")
for line in f_chr.readlines():
    chr = line.strip()[1:]
    if chr.startswith(chrformat):
        chr_list.append(chr)
f_chr.close()

for chr in chr_list:
    f_bash.write("rm -r {}/{}".format(temp, chr) + "\n")
    f_bash.write("mkdir {}/{}".format(temp, chr) + "\n")
    f_bash.write("mkdir {}/{}/data".format(temp, chr) + "\n")
    f_bash.write("bcftools view --regions {0} {1}/{2}.gz -o {1}/{0}/data/output_{0}.vcf.gz -Oz".format(chr, temp, vcf_path.split("/")[-1]) + "\n")
    f_bash.write("bcftools index -t {}/{}/data/output_{}.vcf.gz".format(temp, chr, chr) + "\n")
    

    f_bash.write("cd {}/{}".format(temp, chr) + "\n")
    f_bash.write("cp {0}/sample_info.tsv {0}/{1}/data".format(temp, chr) + "\n")
    f_bash.write("cp {}/run_lostruct.R .".format(temp) + "\n")
    f_bash.write("chmod 700 run_lostruct.R" + "\n")
    f_bash.write("cp {}/summarize_run.Rmd .".format(temp) + "\n")
    f_bash.write("chmod 700 summarize_run.Rmd" + "\n")

    f_bash.write("./run_lostruct.R -i data -t snp -s {} -I data/sample_info.tsv -j 0001".format(snpsize) + "\n")
    f_bash.write("Rscript -e \'templater::render_template(\"summarize_run.Rmd\",output=\"lostruct_results/type_snp_size_{}_weights_none_jobid_0001/run_summary.html\",change.rootdir=TRUE)\'".format(snpsize) + "\n\n")

f_bash.close()
