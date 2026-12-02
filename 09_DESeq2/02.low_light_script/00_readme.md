**00.软件信息**

（1）/usr/local/bin/fastp

&#x09;fastp 0.24.0

（2）/usr/local/bin/STAR

&#x09;2.7.11b

（3）/usr/local/bin/samtools

&#x09;samtools 1.21

（4）/mnt/see01/home/zhangyu/miniconda3/envs/multiqc\_env/bin/python3

&#x09;Python 3.14.3

（5）/mnt/see01/home/zhangyu/miniconda3/envs/subread/bin/featureCounts

&#x09;featureCounts v2.1.1

（6）R version 4.5.3

&#x09;详细R包信息：\~/03\_SouthKorea\_article/lowlight/09\_DESeq2/02\_DEG/sessionInfo\_DESeq2.txt



**1.原始数据MD5检查与重命名**

nohup bash -c 'md5sum -c data\_md5.txt > md5\_check.log 2>\&1' \\

&#x20;   > md5\_nohup.log 2>\&1 < /dev/null \&



tail -n +2 rename.txt | while read -r old new; do

&#x20;   for mate in 1 2; do

&#x20;       mv -n "${old}\_${mate}.fq.gz" "${new}\_${mate}.fq.gz"

&#x20;   done

done



**2.原始数据过滤-fastp+fastqc+multiqc**

conda activate multiqc\_env



FASTQC\_THREADS=32 FASTP\_THREADS=32 \\

nohup bash 00\_scripts/run\_lowlight\_qc.sh \\

&#x20;   > log/lowlight\_qc\_pipeline.log 2>\&1 < /dev/null \&



**3.参考基因组文件**

\~/03\_SouthKorea\_article/00\_genome/hap1.main.SM.fa

\~/03\_SouthKorea\_article/00\_genome/hap1.main.SM.fa.fai

\~/03\_SouthKorea\_article/00\_genome/Zostera\_marina.gff3

\~/03\_SouthKorea\_article/00\_genome/Zostera\_marina.gtf



**4.STAR建索引+STAR比对+QC汇总结果**

1.建索引

nohup env THREADS=32 \\

&#x20;   bash 00\_scripts/01\_build\_STAR\_index\_lowlight.sh \\

&#x20;   > log/05\_STAR\_index\_build.log 2>\&1 < /dev/null \&

详细信息：cat 05\_STAR\_index/index\_provenance.txt



2.比对

ulimit -n 65536

nohup env THREADS=32 QC\_THREADS=8 SORT\_RAM=32000000000 \\

&#x20;   bash 00\_scripts/02\_run\_STAR\_32\_lowlight.sh \\

&#x20;   > log/06\_STAR\_alignment.log 2>\&1 < /dev/null \&



3.汇总32个样本的STAR QC结果

bash 00\_scripts/03\_summarize\_STAR\_QC\_lowlight.sh \\

&#x20; 2>\&1 | tee log/07\_STAR\_QC\_summary.log



**5.featureCounts定量**

conda activate subread

nohup env THREADS=32 \\

&#x20;   bash 00\_scripts/01\_run\_featureCounts\_lowlight.sh \\

&#x20;   > log/featureCounts.run.log \\

&#x20;   2>\&1 < /dev/null \&



**6.DESeq2**

conda activate rnaseq\_R



nohup Rscript 00\_scripts/01\_DESeq2\_QC\_lowlight.R \\

&#x20;   > 09\_DESeq2/01\_QC/DESeq2\_QC.run.log \\

&#x20;   2>\&1 < /dev/null \&

&#x20;   

nohup Rscript 00\_scripts/02\_DESeq2\_DEG\_lowlight.R \\

&#x20;   > 09\_DESeq2/02\_DEG/DESeq2\_DEG.run.log \\

&#x20;   2>\&1 < /dev/null \&



**7.Zmar\_015735 (CAO)绘图**

conda activate rnaseq\_R



Rscript 00\_scripts/plot\_CAO\_LL60\_vs\_HL150.R



**8.q-PCR**

conda activate rnaseq\_R

Rscript plot\_CAO\_qpcr\_LL60\_vs\_HL150.R

