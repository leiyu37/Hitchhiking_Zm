
library(ggplot2)

obj <- read.table("Rinput.txt", header = TRUE)

pdf("jbkb_tajimasd.pdf", width = 6, height = 2)
ggplot(obj, aes(NUM, TajimaD), group = CHROM) +
  geom_point(aes(color = CHROM), size = .2) +
  theme_classic() +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank()) +
  xlab("") +
  geom_hline(yintercept = -2.5, linetype = "dashed") +
  ylab("Tajima's D")
dev.off()

obj01 <- subset(obj, TajimaD < -2.5 & CHROM == "chr05")

write.table(obj01, file = "lowD.txt", append = FALSE, quote = FALSE, sep = "\t",
            eol = "\n", na = "NA", dec = ".", row.names = FALSE,
            col.names = TRUE, qmethod = c("escape", "double"),
            fileEncoding = "")


obj <- read.table("lowD.txt", header = TRUE)
pdf("lowD.pdf", width = 6, height = 2)
ggplot(obj, aes(BIN_START)) +
  geom_histogram() +
  theme_classic() +
  geom_vline(xintercept = 28246682)
dev.off()
