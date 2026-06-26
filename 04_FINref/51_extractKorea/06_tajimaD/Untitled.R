library(ggplot2)

obj <- read.table("output_prefix.Tajima.D", header = TRUE)

pdf("TajimaD.pdf", width = 4, height = 4)
ggplot(obj, aes(BIN_START, TajimaD))  +
  geom_point() +
  geom_hline(yintercept = -2.5, linetype = "dashed") +
  scale_y_continuous(breaks = c(-2.5, 0, 2.5)) +
  theme_classic()
dev.off()

obj01 <- subset(obj, TajimaD < -2.5)

414
Chr02
4140000
200
-2.67848
