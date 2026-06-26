# 加载必要的R包
library(DESeq2)
library(ggplot2)

# 1. 读取并准备计数矩阵 (假设文件名为 counts_clean.txt)
#    这个文件应该没有注释行，第一列是基因名，后续列是样本计数。
count_data <- read.table("counts_inversion.txt", header = TRUE, row.names = 1)

# 2. 读取样本信息表 (coldata)
#    这个文件描述了每个样本所属的实验条件。必须确保行名与count_data的列名完全一致。
coldata <- read.table("sample_info.txt", row.names = 1, header = TRUE)

# 4. 构建 DESeqDataSet 对象
dds <- DESeqDataSetFromMatrix(countData = count_data,
                              colData = coldata,
                              design = ~ condition) # 指定实验设计

# 6. 运行DESeq2差异表达分析
dds <- DESeq(dds)

# 7. 提取结果 (例如比较 treated vs control)
res <- results(dds, contrast = c("condition", "A", "P"))

sig_genes <- subset(res, padj < 0.01)
# 8. 查看结果摘要
summary(sig_genes)

# 9. 将结果保存为CSV文件
res_df <- as.data.frame(sig_genes)

res_df$gene <- rownames(res_df)
write.csv(res_df, "deseq2_results.csv", row.names = TRUE)


d <- plotCounts(dds, gene="Zmar_015246", intgroup="condition", returnData=TRUE)
pdf("Zmar_015246.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015272", intgroup="condition", returnData=TRUE)
pdf("Zmar_015272.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015274", intgroup="condition", returnData=TRUE)
pdf("Zmar_015274.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015283", intgroup="condition", returnData=TRUE)
pdf("Zmar_015283.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015323", intgroup="condition", returnData=TRUE)
pdf("Zmar_015323.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015335", intgroup="condition", returnData=TRUE)
pdf("Zmar_015335.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015385", intgroup="condition", returnData=TRUE)
pdf("Zmar_015385.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015403", intgroup="condition", returnData=TRUE)
pdf("Zmar_015403.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015431", intgroup="condition", returnData=TRUE)
pdf("Zmar_015431.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015434", intgroup="condition", returnData=TRUE)
pdf("Zmar_015434.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015456", intgroup="condition", returnData=TRUE)
pdf("Zmar_015456.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015492", intgroup="condition", returnData=TRUE)
pdf("Zmar_015492.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_019439", intgroup="condition", returnData=TRUE)
pdf("Zmar_019439.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015631", intgroup="condition", returnData=TRUE)
pdf("Zmar_015631.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015697", intgroup="condition", returnData=TRUE)
pdf("Zmar_015697.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015702", intgroup="condition", returnData=TRUE)
pdf("Zmar_015702.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015704", intgroup="condition", returnData=TRUE)
pdf("Zmar_015704.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015705", intgroup="condition", returnData=TRUE)
pdf("Zmar_015705.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015706", intgroup="condition", returnData=TRUE)
pdf("Zmar_015706.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015707", intgroup="condition", returnData=TRUE)
pdf("Zmar_015707.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015729", intgroup="condition", returnData=TRUE)
pdf("Zmar_015729.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015731", intgroup="condition", returnData=TRUE)
pdf("Zmar_015731.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015737", intgroup="condition", returnData=TRUE)
pdf("Zmar_015737.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015780", intgroup="condition", returnData=TRUE)
pdf("Zmar_015780.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015786", intgroup="condition", returnData=TRUE)
pdf("Zmar_015786.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015794", intgroup="condition", returnData=TRUE)
pdf("Zmar_015794.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015796", intgroup="condition", returnData=TRUE)
pdf("Zmar_015796.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015834", intgroup="condition", returnData=TRUE)
pdf("Zmar_015834.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015895", intgroup="condition", returnData=TRUE)
pdf("Zmar_015895.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015910", intgroup="condition", returnData=TRUE)
pdf("Zmar_015910.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015919", intgroup="condition", returnData=TRUE)
pdf("Zmar_015919.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015927", intgroup="condition", returnData=TRUE)
pdf("Zmar_015927.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015928", intgroup="condition", returnData=TRUE)
pdf("Zmar_015928.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015950", intgroup="condition", returnData=TRUE)
pdf("Zmar_015950.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

d <- plotCounts(dds, gene="Zmar_015954", intgroup="condition", returnData=TRUE)
pdf("Zmar_015954.pdf", width = 4, height = 3)
ggplot(d, aes(x=condition, y=count)) +
geom_point(shape = 4) +
theme_classic()
dev.off()

