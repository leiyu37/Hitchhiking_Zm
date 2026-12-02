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

mumgp01 <- subset(mumgp, rid == "chr01")
pdf("chr01.pdf", width = 5, height = 30)
ggplot(mumgp01, aes(x=rs, xend=re, y=qs, yend=qe, colour=strand)) + geom_segment() +
geom_point(alpha=.5) + facet_grid(qid~., scales='free', space='free', switch='y') +
theme_bw() + theme(strip.text.y=element_text(angle=180, size=5), legend.position.inside=c(.99,.01), legend.justification=c(1,0), strip.background=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank()) +
xlab('FIN') + ylab('USAG_hap01') + scale_colour_brewer(palette='Set1')
dev.off()

mumgp01 <- subset(mumgp, rid == "chr02")
pdf("chr02.pdf", width = 5, height = 30)
ggplot(mumgp01, aes(x=rs, xend=re, y=qs, yend=qe, colour=strand)) + geom_segment() +
geom_point(alpha=.5) + facet_grid(qid~., scales='free', space='free', switch='y') +
theme_bw() + theme(strip.text.y=element_text(angle=180, size=5), legend.position.inside=c(.99,.01), legend.justification=c(1,0), strip.background=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank()) +
xlab('FIN') + ylab('USAG_hap01') + scale_colour_brewer(palette='Set1')
dev.off()

mumgp01 <- subset(mumgp, rid == "chr03")
pdf("chr03.pdf", width = 5, height = 30)
ggplot(mumgp01, aes(x=rs, xend=re, y=qs, yend=qe, colour=strand)) + geom_segment() +
geom_point(alpha=.5) + facet_grid(qid~., scales='free', space='free', switch='y') +
theme_bw() + theme(strip.text.y=element_text(angle=180, size=5), legend.position.inside=c(.99,.01), legend.justification=c(1,0), strip.background=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank()) +
xlab('FIN') + ylab('USAG_hap01') + scale_colour_brewer(palette='Set1')
dev.off()

mumgp01 <- subset(mumgp, rid == "chr04")
pdf("chr04.pdf", width = 5, height = 30)
ggplot(mumgp01, aes(x=rs, xend=re, y=qs, yend=qe, colour=strand)) + geom_segment() +
geom_point(alpha=.5) + facet_grid(qid~., scales='free', space='free', switch='y') +
theme_bw() + theme(strip.text.y=element_text(angle=180, size=5), legend.position.inside=c(.99,.01), legend.justification=c(1,0), strip.background=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank()) +
xlab('FIN') + ylab('USAG_hap01') + scale_colour_brewer(palette='Set1')
dev.off()

mumgp01 <- subset(mumgp, rid == "chr05")
pdf("chr05.pdf", width = 5, height = 30)
ggplot(mumgp01, aes(x=rs, xend=re, y=qs, yend=qe, colour=strand)) + geom_segment() +
geom_point(alpha=.5) + facet_grid(qid~., scales='free', space='free', switch='y') +
theme_bw() + theme(strip.text.y=element_text(angle=180, size=5), legend.position.inside=c(.99,.01), legend.justification=c(1,0), strip.background=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank()) +
xlab('FIN') + ylab('USAG_hap01') + scale_colour_brewer(palette='Set1')
dev.off()

mumgp01 <- subset(mumgp, rid == "chr06")
pdf("chr06.pdf", width = 5, height = 30)
ggplot(mumgp01, aes(x=rs, xend=re, y=qs, yend=qe, colour=strand)) + geom_segment() +
geom_point(alpha=.5) + facet_grid(qid~., scales='free', space='free', switch='y') +
theme_bw() + theme(strip.text.y=element_text(angle=180, size=5), legend.position.inside=c(.99,.01), legend.justification=c(1,0), strip.background=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank()) +
xlab('FIN') + ylab('USAG_hap01') + scale_colour_brewer(palette='Set1')
dev.off()


mumgp01 <- subset(mumgp, rid == "chr05" & qid == "ptg000003l")
pdf("chr05.pdf", width = 6, height = 1.5)
ggplot(mumgp01, aes(x=rs, xend=re, y=qs, yend=qe, colour=strand)) + geom_segment() +
  geom_point(alpha=.5) + facet_grid(qid~., scales='free', space='free', switch='y') +
  theme_bw() + theme(strip.text.y=element_text(angle=180, size=5), legend.position.inside=c(.99,.01), legend.justification=c(1,0), strip.background=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank()) +
  xlab('QB_hap01:chr05') + ylab('Zostera pacifica') + scale_colour_brewer(palette='Set1') +
  geom_vline(xintercept = 28246682, linetype = "dashed")
dev.off()

