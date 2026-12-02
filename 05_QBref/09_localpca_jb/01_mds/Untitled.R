
library(ggplot2)

obj <- read.table("mds_coords.txt", header = TRUE)

pdf("jb_mds1.pdf", width = 4, height = 2)
ggplot(obj, aes(NUM, MDS1)) +
  geom_point(aes(color = chrom), size = .2) +
  theme_classic() +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank()) +
  xlab("") +
  ylim(-1, 1) +
  geom_vline(xintercept = 19412, linetype = "dashed") #chr05	28246682	28255207
dev.off()

obj01 <- subset(obj, chrom == "chr05")
ggplot(obj01, aes(NUM, MDS1), group = chrom) +
  geom_point(aes(color = chrom), size = .2) +
  theme_classic() +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank()) +
  xlab("") +
  ylim(-1, 1) +
  geom_hline(yintercept = 0.15)

obj02 <- subset(obj01, MDS1 > 0.15)
min(obj02$window)
[1] 2015
chr05	28246682	28255207
