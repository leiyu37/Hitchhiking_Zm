#!/usr/bin/env Rscript
library(ggplot2)
obj <- read.table("./individualHET.txt", header = TRUE)


pdf("heterozygosity.pdf", width = 30, height = 4)
ggplot(obj, aes(x= Sample, y= F_het))+
  geom_point(shape = 4) +
  xlab("Individual") +
  ylab("Genomic heterozygosity") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1)) +
  geom_hline(yintercept = 0.2, linetype = "dashed")
dev.off()

pdf("his_heterozygosity.pdf", width = 3, height = 3)
ggplot(obj, aes(x= F_het))+
  geom_histogram(binwidth = 0.01) +
  xlab("Number of individuals") +
  xlab("Genomic heterozygosity") +
  theme_classic() +
  geom_vline(xintercept = 0.2, linetype = "dashed")
dev.off()

obj02 <- subset(obj, F_het > 0.2)


write.table(obj02, file = "invHET.txt", append = FALSE, quote = FALSE, sep = "\t",
            eol = "\n", na = "NA", dec = ".", row.names = FALSE,
            col.names = FALSE, qmethod = c("escape", "double"),
            fileEncoding = "")
