#!/usr/bin/env Rscript
library(ggplot2)
obj <- read.table("individualHET.txt", header = TRUE)

pdf("heterozygosity.pdf", width = 150, height = 4)

ggplot(obj) + 
  aes(Sample, F_het) + 
  geom_point() +
  ylab("Genomic heterozygosity") +
  xlab("Sample") +
  theme_classic() +
  geom_hline(yintercept = 0.10)

dev.off()

obj01 <- subset(obj, F_het > 0.1)
