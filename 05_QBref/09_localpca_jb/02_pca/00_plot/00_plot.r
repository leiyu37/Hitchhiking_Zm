#!/usr/bin/env Rscript
library(ggplot2)
obj <- read.table("pca.eigenvec.txt", header = FALSE)

pdf("p1p2.pdf",height = 2, width = 3)
ggplot(data = obj, aes(V4, V5)) +
  geom_point(aes(color = V1), shape = 4) +
  xlab("PC1(67.32%)") +
  ylab("PC2(4.18%)") +
  theme_classic() +
  theme(legend.title = element_blank())
dev.off()
