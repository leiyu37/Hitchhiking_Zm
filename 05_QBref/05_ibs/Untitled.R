library(ggplot2)

obj <- read.table("02_distanceMatrix.txt")

pdf("ibs.pdf", width = 6, height = 6)
ggplot(obj, aes(V3)) +
  geom_histogram(binwidth = 0.001) +
  theme_classic() +
  geom_vline(xintercept = 0.01, linetype = "dashed") +
  xlab("Pairwise genetic distance (1-ibs)")
dev.off()


obj01 <- subset(obj, V3 < 0.01)
write.table(obj01, file = "clonemates.txt", append = FALSE, quote = FALSE, sep = "\t",
            eol = "\n", na = "NA", dec = ".", row.names = FALSE,
            col.names = FALSE, qmethod = c("escape", "double"),
            fileEncoding = "")
