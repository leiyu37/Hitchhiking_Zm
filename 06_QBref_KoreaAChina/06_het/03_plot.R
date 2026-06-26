#!/usr/bin/env Rscript
library(ggplot2)
obj <- read.table("./individualHET.txt", header = TRUE)


pdf("heterozygosity.pdf", width = 40, height = 4)
ggplot(obj, aes(x= Sample, y= F_het))+
  geom_point(shape = 4) +
  xlab("Individual") +
  ylab("Genomic heterozygosity") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))
dev.off()

obj01 <- subset(obj, F_het > 0.2)
