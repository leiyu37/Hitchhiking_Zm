library(ggplot2)

obj <- read.table("output_prefix.Tajima.D", header = TRUE)

pdf("TajimaD.pdf", width = 4, height = 4)
ggplot(obj, aes(BIN_START, TajimaD))  +
  geom_point() +
  geom_hline(yintercept = -2.5) +
  theme_classic()
dev.off()

obj01 <- subset(obj, TajimaD < -2.5)


822
chr05
36410000
74
-2.65389
823
chr05
36420000
215
-2.58601