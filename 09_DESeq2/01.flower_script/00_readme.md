**00.软件信息：**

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

&#x09;详细R包信息：\~/03\_SouthKorea\_article/flower/07\_DESeq2/02\_DEG/sessionInfo\_DESeq2.txt



**1.clean data 质控**

WORK=\~/03\_SouthKorea\_article



mkdir -p \~/03\_SouthKorea\_article/flower/01\_clean\_fastqc

mkdir -p \~/03\_SouthKorea\_article/flower/02\_multiqc

nohup fastqc \\

&#x20; -t 36 \\

&#x20; -o "$WORK/flower/01\_clean\_fastqc" \\

&#x20; "$WORK/toYuZhang"/\*.fq.gz \\

&#x20; > "$WORK/flower/01\_clean\_fastqc/fastqc.log" \\

&#x20; 2>\&1 \&



conda activate multiqc\_env

multiqc \\

&#x20; $WORK/flower/01\_clean\_fastqc \\

&#x20; -o $WORK/flower/02\_multiqc \\

&#x20; -n clean\_reads\_multiqc.html



**2. 准备参考基因组**

cp \~/00\_genome/ZQ\_genome/hap1.main.SM.fa \~/03\_SouthKorea\_article/00\_genome/

cp \~/00\_genome/ZQ\_genome/Zostera\_marina.gff3 \~/03\_SouthKorea\_article/00\_genome/



将 GFF 转换成 GTF

conda activate agat\_env

agat\_convert\_sp\_gff2gtf.pl \\

&#x20;   --gff \~/03\_SouthKorea\_article/00\_genome/Zostera\_marina.gff3 \\

&#x20;   --gtf\_version 3 \\

&#x20;   -o \~/03\_SouthKorea\_article/00\_genome/Zostera\_marina.gtf



**3. STAR建索引+STAR比对+QC汇总结果**

1.STAR建索引

cd \~/03\_SouthKorea\_article/flower/scripts

nohup env THREADS=32 bash 01\_build\_STAR\_index.sh \\

&#x20;   > 01\_build\_STAR\_index.nohup.log 2>\&1 \&



2.STAR比对

ulimit -n 65536

nohup env \\

&#x20;   THREADS=32 \\

&#x20;   QC\_THREADS=8 \\

&#x20;   SORT\_RAM=32000000000 \\

&#x20;   bash 02\_run\_STAR\_21.sh A01 \\

&#x20;   > 02\_run\_STAR\_21\_A01.nohup.log 2>\&1 \&



nohup env \\

&#x20;   THREADS=32 \\

&#x20;   QC\_THREADS=8 \\

&#x20;   SORT\_RAM=32000000000 \\

&#x20;   bash 02\_run\_STAR\_21.sh \\

&#x20;   > 02\_run\_STAR\_21.nohup.log 2>\&1 \&



3.汇总21个样本的STAR QC结果

bash summarize\_STAR\_QC\_Zostera\_marina.sh



**4.featureCounts定量**

conda activate subread



nohup env THREADS=32 \\

&#x20;   bash 01\_run\_featureCounts\_Zostera\_marina.sh \\

&#x20;   > ./featureCounts.run.log 2>\&1 \&

&#x20;

上述脚本自动调用02\_summarize\_featureCounts\_Zostera\_marina.py



**5.DESeq2**

conda activate rnaseq\_R



mkdir -p ../07\_DESeq2/01\_QC

Rscript --vanilla 01\_DESeq2\_QC\_Zostera\_marina.R \\

&#x20;   > ../07\_DESeq2/01\_QC/run\_QC.log 2>\&1

&#x20;

mkdir -p ../07\_DESeq2/02\_DEG

Rscript --vanilla 02\_DESeq2\_DEG\_Zostera\_marina.R \\

&#x20;   > ../07\_DESeq2/02\_DEG/run\_DEG.log 2>\&1



**6.SAPK绘图**

cd \~/03\_SouthKorea\_article/flower/scripts

Rscript --vanilla plot\_Zmar\_015731\_Annual\_Perennial.R \\

&#x20;   > ../07\_DESeq2/03\_candidate\_genes/SAPK\_plot.log 2>\&1

&#x20;

删除A05样本后重新绘图

Rscript --vanilla plot\_Zmar\_015731\_without\_A05.R \\

&#x20;   > ../07\_DESeq2/03\_candidate\_genes/SAPK\_without\_A05.log 2>\&1

