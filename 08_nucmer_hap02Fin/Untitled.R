library(GenomicRanges)
library(dplyr)
library(magrittr)
library(knitr)
library(ggplot2)
library(tidyr)

readDelta <- function(deltafile){
  lines = scan(deltafile, 'a', sep='\n', quiet=TRUE)
  lines = lines[-1]
  lines.l = strsplit(lines, ' ')
  lines.len = lapply(lines.l, length) %>% as.numeric
  lines.l = lines.l[lines.len != 1]
  lines.len = lines.len[lines.len != 1]
  head.pos = which(lines.len == 4)
  head.id = rep(head.pos, c(head.pos[-1], length(lines.l)+1)-head.pos)
  mat = matrix(as.numeric(unlist(lines.l[lines.len==7])), 7)
  res = as.data.frame(t(mat[1:5,]))
  colnames(res) = c('rs','re','qs','qe','error')
  res$qid = unlist(lapply(lines.l[head.id[lines.len==7]], '[', 2))
  res$rid = unlist(lapply(lines.l[head.id[lines.len==7]], '[', 1)) %>% gsub('^>', '', .)
  res$strand = ifelse(res$qe-res$qs > 0, '+', '-')
  res
}

mumgp = readDelta("nucmer.delta")


mumgp01 <- subset(mumgp, rid == "Chr02" & qid == "chr05")
pdf("Chr02_chr05_2.pdf", width = 3, height = 2.5)
ggplot(mumgp01, aes(x=rs, xend=re, y=qs, yend=qe, colour=strand)) + geom_segment() +
  geom_point(alpha=.5) + facet_grid(qid~., scales='free', space='free', switch='y') +
  theme_bw() + theme(strip.text.y=element_text(angle=180, size=5), legend.position.inside=c(.99,.01), legend.justification=c(1,0), strip.background=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank()) +
  xlab('FIN_Chr02') + ylab('QB_hap02_Chr05') + scale_colour_brewer(palette='Set1') +
  geom_vline(xintercept = 6000000, linetype = "dashed")
dev.off()

mumgp01 <- subset(mumgp, rid == "Chr01")
pdf("Chr01.pdf", width = 5, height = 30)
ggplot(mumgp01, aes(x=rs, xend=re, y=qs, yend=qe, colour=strand)) + geom_segment() +
geom_point(alpha=.5) + facet_grid(qid~., scales='free', space='free', switch='y') +
theme_bw() + theme(strip.text.y=element_text(angle=180, size=5), legend.position.inside=c(.99,.01), legend.justification=c(1,0), strip.background=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank()) +
xlab('FIN') + ylab('USAG_hap01') + scale_colour_brewer(palette='Set1')
dev.off()

mumgp01 <- subset(mumgp, rid == "Chr02")
pdf("Chr02.pdf", width = 5, height = 30)
ggplot(mumgp01, aes(x=rs, xend=re, y=qs, yend=qe, colour=strand)) + geom_segment() +
geom_point(alpha=.5) + facet_grid(qid~., scales='free', space='free', switch='y') +
theme_bw() + theme(strip.text.y=element_text(angle=180, size=5), legend.position.inside=c(.99,.01), legend.justification=c(1,0), strip.background=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank()) +
xlab('FIN') + ylab('USAG_hap01') + scale_colour_brewer(palette='Set1')
dev.off()

mumgp01 <- subset(mumgp, rid == "Chr03")
pdf("Chr03.pdf", width = 5, height = 30)
ggplot(mumgp01, aes(x=rs, xend=re, y=qs, yend=qe, colour=strand)) + geom_segment() +
geom_point(alpha=.5) + facet_grid(qid~., scales='free', space='free', switch='y') +
theme_bw() + theme(strip.text.y=element_text(angle=180, size=5), legend.position.inside=c(.99,.01), legend.justification=c(1,0), strip.background=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank()) +
xlab('FIN') + ylab('USAG_hap01') + scale_colour_brewer(palette='Set1')
dev.off()

mumgp01 <- subset(mumgp, rid == "Chr04")
pdf("Chr04.pdf", width = 5, height = 30)
ggplot(mumgp01, aes(x=rs, xend=re, y=qs, yend=qe, colour=strand)) + geom_segment() +
geom_point(alpha=.5) + facet_grid(qid~., scales='free', space='free', switch='y') +
theme_bw() + theme(strip.text.y=element_text(angle=180, size=5), legend.position.inside=c(.99,.01), legend.justification=c(1,0), strip.background=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank()) +
xlab('FIN') + ylab('USAG_hap01') + scale_colour_brewer(palette='Set1')
dev.off()

mumgp01 <- subset(mumgp, rid == "Chr05")
pdf("Chr05.pdf", width = 5, height = 30)
ggplot(mumgp01, aes(x=rs, xend=re, y=qs, yend=qe, colour=strand)) + geom_segment() +
geom_point(alpha=.5) + facet_grid(qid~., scales='free', space='free', switch='y') +
theme_bw() + theme(strip.text.y=element_text(angle=180, size=5), legend.position.inside=c(.99,.01), legend.justification=c(1,0), strip.background=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank()) +
xlab('FIN') + ylab('USAG_hap01') + scale_colour_brewer(palette='Set1')
dev.off()

mumgp01 <- subset(mumgp, rid == "Chr06")
pdf("Chr06.pdf", width = 5, height = 30)
ggplot(mumgp01, aes(x=rs, xend=re, y=qs, yend=qe, colour=strand)) + geom_segment() +
geom_point(alpha=.5) + facet_grid(qid~., scales='free', space='free', switch='y') +
theme_bw() + theme(strip.text.y=element_text(angle=180, size=5), legend.position.inside=c(.99,.01), legend.justification=c(1,0), strip.background=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank()) +
xlab('FIN') + ylab('USAG_hap01') + scale_colour_brewer(palette='Set1')
dev.off()

