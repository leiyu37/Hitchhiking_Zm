#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(ggplot2))

WORK <- path.expand("~/03_SouthKorea_article/lowlight")
GENE <- "Zmar_015735"
INDIR <- file.path(WORK, "09_DESeq2/03_candidate_genes", GENE)
OUTDIR <- file.path(INDIR, "LL60_vs_HL150")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
groups <- c("LL60", "HL150")
palette <- c(LL60 = "#00BA38", HL150 = "#F8766D")

# 1. Read the previously exported expression and statistical results.
samples <- read.delim(file.path(INDIR, paste0(GENE, "_sample_expression.tsv")),
                      check.names = FALSE, stringsAsFactors = FALSE)
stats <- read.delim(file.path(INDIR, paste0(GENE, "_DESeq2_statistics.tsv")),
                    check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(all(c("Sample", "Condition", "Normalized_count") %in% names(samples)),
          all(c("Geneid", "Contrast", "DESeq2_padj") %in% names(stats)))
samples <- samples[samples$Condition %in% groups, , drop = FALSE]
expected <- c(sprintf("LL60_%02d", 1:10), sprintf("HL150_%02d", 1:12))
stopifnot(!anyDuplicated(samples$Sample), setequal(samples$Sample, expected))
samples <- samples[match(expected, samples$Sample), , drop = FALSE]
stopifnot(identical(as.character(samples$Condition), c(rep("LL60", 10), rep("HL150", 12))),
          all(is.finite(samples$Normalized_count)), all(samples$Normalized_count >= 0))
samples$Group <- factor(samples$Condition, levels = groups)
samples$X <- match(samples$Condition, groups)
set.seed(20261125)
samples$X_jitter <- samples$X + runif(nrow(samples), -0.17, 0.17)

# 2. Mean and SEM from original DESeq2-normalized counts.
summary_df <- do.call(rbind, lapply(groups, function(g) {
    z <- samples$Normalized_count[samples$Condition == g]
    data.frame(Group = g, N = length(z), Mean = mean(z),
               SD = sd(z), SEM = sd(z)/sqrt(length(z)))
}))
summary_df$X <- match(summary_df$Group, groups)

# 3. Reuse the BH-adjusted p value from the three-group model.
stat <- stats[which(stats$Geneid == GENE & stats$Contrast == "LL60_vs_HL150"), , drop = FALSE]
stopifnot(nrow(stat) == 1L)
fdr <- stat$DESeq2_padj[1]
stopifnot(is.na(fdr) || (is.finite(fdr) && fdr >= 0 && fdr <= 1))
stars <- if (is.na(fdr)) "NA" else if (fdr < 0.0001) "****" else
    if (fdr < 0.001) "***" else if (fdr < 0.01) "**" else
    if (fdr < 0.05) "*" else "ns"
sig_label <- if (is.na(fdr)) "FDR unavailable" else if (fdr < 0.0001)
    paste0(stars, " (FDR < 0.0001)") else
    sprintf("%s (FDR = %.3f)", stars, fdr)

# 4. Draw mean +/- SEM bars, individual points, and one FDR bracket.
upper <- max(1, samples$Normalized_count, summary_df$Mean + summary_df$SEM)
by <- upper * 1.12
tick <- upper * 0.025
fig <- ggplot() +
    geom_col(data = summary_df, aes(X, Mean, fill = Group),
             width = 0.62, alpha = 0.82, colour = "black", linewidth = 0.35) +
    geom_errorbar(data = summary_df,
                  aes(X, ymin = pmax(Mean - SEM, 0), ymax = Mean + SEM),
                  width = 0.16, linewidth = 0.65) +
    geom_point(data = samples, aes(X_jitter, Normalized_count, colour = Group),
               shape = 21, fill = "white", size = 3.1, stroke = 1.05) +
    annotate("segment", x = 1, xend = 2, y = by, yend = by, linewidth = 0.55) +
    annotate("segment", x = c(1, 2), xend = c(1, 2),
             y = by - tick, yend = by, linewidth = 0.55) +
    annotate("text", x = 1.5, y = by + upper * 0.05,
             label = sig_label, size = 4.2, fontface = "bold") +
    scale_fill_manual(values = palette, guide = "none") +
    scale_colour_manual(values = palette, guide = "none") +
    scale_x_continuous(breaks = c(1, 2),
                       labels = paste0(groups, "\n(n = ", summary_df$N, ")"),
                       limits = c(0.5, 2.5), expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0))) +
    coord_cartesian(ylim = c(0, upper * 1.32)) +
    labs(title = expression("Zmar_015735 (" * italic(CAO) * ")"),
         x = expression("Light treatment (" * mu * "mol photons " * m^{-2} * s^{-1} * ")"),
         y = "Normalized read counts (DESeq2)") +
    theme_classic(base_size = 13) +
    theme(plot.title = element_text(hjust = 0.5, size = 16),
          axis.title = element_text(size = 12),
          axis.text = element_text(colour = "black"),
          axis.line = element_line(linewidth = 0.55))

# 5. Export without overwriting the original three-group figure.
prefix <- file.path(OUTDIR, "Zmar_015735_CAO_LL60_vs_HL150")
ggsave(paste0(prefix, ".pdf"), fig, width = 5.6, height = 5.6,
       device = grDevices::pdf, useDingbats = FALSE, bg = "white")
ggsave(paste0(prefix, ".png"), fig, width = 5.6, height = 5.6, dpi = 600, bg = "white")
ggsave(paste0(prefix, ".tiff"), fig, width = 5.6, height = 5.6, dpi = 600,
       compression = "lzw", bg = "white")
write.table(samples[, c("Sample", "Condition", "Normalized_count")],
            paste0(prefix, "_sample_expression.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(summary_df[, c("Group", "N", "Mean", "SD", "SEM")],
            paste0(prefix, "_group_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(stat, paste0(prefix, "_DESeq2_statistics.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
print(summary_df)
print(stat)
message("Output: ", OUTDIR)
