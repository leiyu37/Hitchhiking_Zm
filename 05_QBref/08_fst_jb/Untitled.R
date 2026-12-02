
library(ggplot2)

obj <- read.table("output_prefix.txt", header = TRUE)

pdf("jb_fst.pdf", width = 4, height = 2)
ggplot(obj, aes(NUM, WEIR_AND_COCKERHAM_FST), group = CHROM) +
  geom_point(aes(color = CHROM), size = .2) +
  theme_classic() +
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank()) +
  xlab("") +
  ylab("FST") +
  ylim(0, 1)
  #geom_vline(xintercept = )
dev.off()
