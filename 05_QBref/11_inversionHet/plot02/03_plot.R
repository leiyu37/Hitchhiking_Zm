#!/usr/bin/env Rscript
library(ggplot2)
obj <- read.table("04_addGeno.txt", header = TRUE)

pdf("heterozygosity.pdf", width = 4, height = 3)

ggplot(obj) + 
  aes(x= F_het, fill = INV_Genotype) + 
  geom_histogram(binwidth = 0.005) +
  scale_fill_manual(values = c("blue", "magenta", "orange")) +
  xlab("Genomic heterozygosity") +
  ylab("Number of individuals") +
  theme_classic()

dev.off()
