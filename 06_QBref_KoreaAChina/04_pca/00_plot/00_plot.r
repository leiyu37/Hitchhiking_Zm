#!/usr/bin/env Rscript
library(ggplot2)
obj <- read.table("../pca.eigenvec.txt", header = FALSE)

pdf("p1p2.pdf",height = 4, width = 6)
ggplot(data = obj, aes(V3, V4)) +
  geom_point(shape = 4) +
  xlab("PC1(49.82%)") +
  ylab("PC2(14.28%)") +
  theme_classic() +
  theme(legend.title = element_blank()) +
  geom_vline(xintercept = -0.03, linetype = "dashed") +
  geom_vline(xintercept = 0.05, linetype = "dashed")
dev.off()


obj01 <- subset(obj, V3 < -0.03, select = V1)
write.table(obj01, file = "inv_11.txt", quote = FALSE, sep = "\t", row.names = FALSE, col.names = FALSE)

obj01 <- subset(obj, V3 > 0.05, select = V1)
write.table(obj01, file = "inv_00.txt", quote = FALSE, sep = "\t", row.names = FALSE, col.names = FALSE)

obj01 <- subset(obj, V3 < 0.05 & V3 > -0.03 , select = V1)
write.table(obj01, file = "inv_het.txt", quote = FALSE, sep = "\t", row.names = FALSE, col.names = FALSE)
