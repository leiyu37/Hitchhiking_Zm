library(ggplot2)

obj <- read.table("01_combine.txt", header = TRUE)

pdf("sh.pdf", width = 6, height = 6)
ggplot(obj, aes(SH)) +
  geom_histogram(binwidth = 0.001) +
  theme_classic() +
  geom_vline(xintercept = 0.95, linetype = "dashed") +
  xlab("Shared Heterozygosity Index (SH)")
dev.off()


obj01 <- subset(obj, SH > 0.95)
write.table(obj01, file = "clonemates.txt", append = FALSE, quote = FALSE, sep = "\t",
            eol = "\n", na = "NA", dec = ".", row.names = FALSE,
            col.names = FALSE, qmethod = c("escape", "double"),
            fileEncoding = "")
