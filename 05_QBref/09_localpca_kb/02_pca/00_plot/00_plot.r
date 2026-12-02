#!/usr/bin/env Rscript
library(ggplot2)
obj <- read.table("pca.eigenvec.txt", header = FALSE)

pdf("p1p2.pdf",height = 2, width = 3)
ggplot(data = obj, aes(V4, V5)) +
  geom_point(aes(color = V1), shape = 4) +
  xlab("PC1(63.47%)") +
  ylab("PC2(3.66%)") +
  theme_classic() +
  theme(legend.title = element_blank())
dev.off()
