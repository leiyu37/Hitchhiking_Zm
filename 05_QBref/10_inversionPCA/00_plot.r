#!/usr/bin/env Rscript
library(ggplot2)
obj <- read.table("pca.eigenvec.txt", header = FALSE)

pdf("p1p2.pdf",height = 3, width = 4)
ggplot(data = obj, aes(V4, V5)) +
  geom_point(aes(color = factor(V1)), shape = 4) +
  xlab("PC1(53.14%)") +
  ylab("PC2(11.54%)") +
  theme_classic() +
  theme(legend.title = element_blank()) +
  scale_color_manual(values = c("GZK" = "blue", "JB.D" = "blue", "JB.S" = "green", "KB.D" = "orange", "KB.S" = "red", "SL" = "orange", "QB" = "green", "TS" = "red")) +
  geom_vline(xintercept = 0.05) +
  geom_vline(xintercept = 0)
dev.off()



obj01 <- subset(obj, V4 > 0.05, select = V2)

write.table(obj01, file = "invB.txt", append = FALSE, quote = FALSE, sep = "\t",
            eol = "\n", na = "NA", dec = ".", row.names = FALSE,
            col.names = FALSE, qmethod = c("escape", "double"),
            fileEncoding = "")

obj02 <- subset(obj, V4 > 0 & V4 < 0.05, select = V2)

write.table(obj02, file = "invHET.txt", append = FALSE, quote = FALSE, sep = "\t",
            eol = "\n", na = "NA", dec = ".", row.names = FALSE,
            col.names = FALSE, qmethod = c("escape", "double"),
            fileEncoding = "")

obj03 <- subset(obj, V4 < 0, select = V2)

write.table(obj03, file = "invA.txt", append = FALSE, quote = FALSE, sep = "\t",
            eol = "\n", na = "NA", dec = ".", row.names = FALSE,
            col.names = FALSE, qmethod = c("escape", "double"),
            fileEncoding = "")