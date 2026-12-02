#!/usr/bin/env Rscript
# ============================================================
# Zostera marina RNA-seq differential expression analysis
# P vs A: positive log2FC = higher expression in P;
#         negative log2FC = higher expression in A.
# Based on the supplied 02_DESeq2_DEG.R example.
# Requires 01_DESeq2_QC_Zostera_marina.R to run first.
# Main DEG definition: padj < 0.05 and |apeglm shrunken LFC| >= 1.
# ============================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(ggplot2)
  library(pheatmap)
})

WORK <- path.expand("~/03_SouthKorea_article/flower")
qc_dir <- file.path(WORK, "07_DESeq2", "01_QC")
outdir <- file.path(WORK, "07_DESeq2", "02_DEG")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

dds_file <- file.path(qc_dir, "dds_QC.rds")
if (!file.exists(dds_file)) stop("Run 01_DESeq2_QC first: missing ", dds_file)
dds <- readRDS(dds_file)
expected_samples <- c(sprintf("A%02d", 1:11), sprintf("P%02d", 1:10))
stopifnot(identical(colnames(dds), expected_samples))
stopifnot(identical(as.character(dds$condition), c(rep("A", 11), rep("P", 10))))
dds$condition <- relevel(factor(dds$condition), ref = "A")
metadata <- as.data.frame(colData(dds))

write_tsv <- function(x, path, row_names = FALSE, col_names = TRUE) {
  write.table(x, file = path, sep = "\t", quote = FALSE,
              row.names = row_names, col.names = col_names, na = "NA")
}

# DESeq2 default Cook's handling, including automatic replacement where eligible.
dds <- DESeq(dds)
saveRDS(dds, file.path(outdir, "DESeq2_dds.rds"))

# -----------------------------------------------
# Cook's distance QC and count replacement audit
# -----------------------------------------------
if (!"cooks" %in% assayNames(dds)) stop("DESeq2 Cook's distances were not generated")
cooks <- assays(dds)[["cooks"]]
mm <- model.matrix(design(dds), data = as.data.frame(colData(dds)))
p <- ncol(mm)
m <- ncol(dds)
if (m <= p) stop("Too few samples for Cook's cutoff")
cooks_cutoff <- qf(0.99, df1 = p, df2 = m - p)
write_tsv(data.frame(Samples = m, Model_parameters = p,
                     DF1 = p, DF2 = m - p, Cooks_cutoff = cooks_cutoff),
          file.path(outdir, "Cooks_distance_cutoff.tsv"))

safe_stat <- function(x, f) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  f(x)
}

sample_cooks <- data.frame(
  Sample = colnames(cooks),
  Condition = as.character(dds$condition),
  Mean_Cooks = apply(cooks, 2, safe_stat, f = mean),
  Median_Cooks = apply(cooks, 2, safe_stat, f = median),
  Max_Cooks = apply(cooks, 2, safe_stat, f = max),
  N_Cooks_gt_1 = colSums(cooks > 1, na.rm = TRUE),
  N_Cooks_gt_5 = colSums(cooks > 5, na.rm = TRUE),
  N_Cooks_gt_default_cutoff = colSums(cooks > cooks_cutoff, na.rm = TRUE),
  Fraction_gt_default_cutoff = colMeans(cooks > cooks_cutoff, na.rm = TRUE),
  row.names = NULL
)
sample_cooks <- sample_cooks[order(sample_cooks$N_Cooks_gt_default_cutoff,
                                  decreasing = TRUE), , drop = FALSE]
write_tsv(sample_cooks, file.path(outdir, "Cooks_distance_sample_summary.tsv"))

gene_max <- apply(cooks, 1, safe_stat, f = max)
gene_mean <- apply(cooks, 1, safe_stat, f = mean)
gene_n_above <- rowSums(cooks > cooks_cutoff, na.rm = TRUE)
sample_with_max <- apply(cooks, 1, function(x) {
  valid <- which(is.finite(x))
  if (!length(valid)) return(NA_character_)
  colnames(cooks)[valid[which.max(x[valid])]]
})
gene_cooks <- data.frame(Geneid = rownames(cooks),
                         Mean_Cooks = gene_mean,
                         Max_Cooks = gene_max,
                         N_samples_above_cutoff = gene_n_above,
                         Sample_with_max_Cooks = sample_with_max,
                         row.names = NULL)
gene_cooks <- gene_cooks[order(gene_cooks$Max_Cooks, decreasing = TRUE,
                              na.last = TRUE), , drop = FALSE]
write_tsv(gene_cooks, file.path(outdir, "Cooks_distance_gene_summary.tsv"))
write_tsv(head(gene_cooks, 100), file.path(outdir, "Cooks_distance_top100.tsv"))

replacement_summary <- data.frame(Sample = colnames(dds),
                                  Condition = as.character(dds$condition),
                                  N_replaced_counts = 0L)
if ("replaceCounts" %in% assayNames(dds)) {
  original <- counts(dds, normalized = FALSE)
  replacement <- assays(dds)[["replaceCounts"]]
  changed <- replacement != original
  changed[is.na(changed)] <- FALSE
  replacement_summary$N_replaced_counts <- colSums(changed)
}
total_replaced <- sum(replacement_summary$N_replaced_counts)
write_tsv(replacement_summary, file.path(outdir, "Cooks_replacement_summary.tsv"))

cooks_long <- data.frame(
  Sample = rep(colnames(cooks), each = nrow(cooks)),
  Cooks = as.vector(cooks)
)
cooks_long <- cooks_long[is.finite(cooks_long$Cooks), , drop = FALSE]
cooks_long$Condition <- factor(substr(cooks_long$Sample, 1, 1), levels = c("A", "P"))
cooks_long$log10_Cooks_plus_1 <- log10(cooks_long$Cooks + 1)
p_cooks <- ggplot(cooks_long, aes(x = Sample, y = log10_Cooks_plus_1,
                                  fill = Condition)) +
  geom_boxplot(outlier.size = 0.35) +
  geom_hline(yintercept = log10(cooks_cutoff + 1), linetype = "dashed") +
  labs(x = NULL, y = "log10(Cook's distance + 1)") +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 60, hjust = 1))
ggsave(file.path(outdir, "Cooks_distance_boxplot.pdf"), p_cooks,
       width = 11, height = 6)
ggsave(file.path(outdir, "Cooks_distance_boxplot.png"), p_cooks,
       width = 11, height = 6, dpi = 350)

valid_cook_genes <- gene_cooks$Geneid[is.finite(gene_cooks$Max_Cooks)]
if (length(valid_cook_genes) >= 2L) {
  top_cooks <- head(valid_cook_genes, 50L)
  h <- log10(cooks[top_cooks, , drop = FALSE] + 1)
  h[!is.finite(h)] <- NA_real_
  good <- rowSums(is.finite(h)) >= 2L
  h <- h[good, , drop = FALSE]
  if (nrow(h) >= 2L) {
    # Nonfinite entries used only in visualization are filled by row medians.
    for (i in seq_len(nrow(h))) {
      h[i, !is.finite(h[i, ])] <- median(h[i, ], na.rm = TRUE)
    }
    ann <- data.frame(Condition = factor(as.character(dds$condition),
                                         levels = c("A", "P")))
    rownames(ann) <- colnames(h)
    pdf(file.path(outdir, "Cooks_distance_top50_heatmap.pdf"),
        width = 10, height = 11)
    pheatmap(h, annotation_col = ann, fontsize_row = 6,
             border_color = NA, main = "Top genes by Cook's distance")
    dev.off()
  }
}

# -----------------------------------------------
# P vs A: Wald test and apeglm LFC shrinkage
# -----------------------------------------------
coef_names <- resultsNames(dds)
writeLines(coef_names, file.path(outdir, "DESeq2_coefficients.txt"))
coef_name <- "condition_P_vs_A"
if (!(coef_name %in% coef_names)) {
  stop("Expected DESeq2 coefficient not found: ", coef_name,
       "; available: ", paste(coef_names, collapse = ", "))
}
res_raw <- results(dds, contrast = c("condition", "P", "A"), alpha = 0.05)
res_shrink <- lfcShrink(dds, coef = coef_name, type = "apeglm")

result_table <- data.frame(
  Geneid = rownames(res_raw),
  baseMean = res_raw$baseMean,
  log2FC_raw = res_raw$log2FoldChange,
  lfcSE_raw = res_raw$lfcSE,
  stat = res_raw$stat,
  pvalue = res_raw$pvalue,
  padj = res_raw$padj,
  log2FC_shrunken = res_shrink$log2FoldChange,
  lfcSE_shrunken = res_shrink$lfcSE,
  stringsAsFactors = FALSE
)
lookup <- match(result_table$Geneid, gene_cooks$Geneid)
result_table$Max_Cooks <- gene_cooks$Max_Cooks[lookup]
result_table$N_samples_Cooks_above_cutoff <- gene_cooks$N_samples_above_cutoff[lookup]
result_table$Sample_with_max_Cooks <- gene_cooks$Sample_with_max_Cooks[lookup]

result_table$Regulation <- "NS"
valid <- is.finite(result_table$padj) &
         is.finite(result_table$log2FC_shrunken) &
         result_table$padj < 0.05
result_table$Regulation[valid & result_table$log2FC_shrunken >= 1] <- "Up"
result_table$Regulation[valid & result_table$log2FC_shrunken <= -1] <- "Down"
result_table <- result_table[order(result_table$padj, na.last = TRUE), , drop = FALSE]

DEGs <- result_table[result_table$Regulation != "NS", , drop = FALSE]
UP <- result_table[result_table$Regulation == "Up", , drop = FALSE]
DOWN <- result_table[result_table$Regulation == "Down", , drop = FALSE]
write_tsv(result_table, file.path(outdir, "DESeq2_all_results.tsv"))
write_tsv(DEGs, file.path(outdir, "DESeq2_DEGs.tsv"))
write_tsv(UP, file.path(outdir, "DESeq2_upregulated_in_P.tsv"))
write_tsv(DOWN, file.path(outdir, "DESeq2_upregulated_in_A.tsv"))

summary_df <- data.frame(
  Comparison = "P_vs_A", Samples_A = 11, Samples_P = 10,
  Genes_tested_after_filter = nrow(result_table),
  Genes_with_padj_NA = sum(is.na(result_table$padj)),
  Genes_with_pvalue_NA = sum(is.na(result_table$pvalue)),
  Significant_DEGs = nrow(DEGs), Up_in_P = nrow(UP), Up_in_A = nrow(DOWN),
  Padj_threshold = 0.05, Abs_shrunken_log2FC_threshold = 1,
  Cooks_default_cutoff = cooks_cutoff,
  Genes_any_Cooks_above_cutoff = sum(gene_n_above > 0),
  Total_automatically_replaced_counts = total_replaced
)
write_tsv(summary_df, file.path(outdir, "DEG_summary.tsv"))

norm <- counts(dds, normalized = TRUE)
write_tsv(data.frame(Geneid = rownames(norm), as.data.frame(norm),
                     check.names = FALSE),
          file.path(outdir, "normalized_counts.tsv"))

pdf(file.path(outdir, "dispersion_plot.pdf"), width = 7, height = 6)
plotDispEsts(dds)
dev.off()

pdf(file.path(outdir, "MA_plot.pdf"), width = 7.5, height = 6)
plotMA(res_shrink, alpha = 0.05, ylim = c(-6, 6),
       main = "P vs A (apeglm shrunken LFC)")
abline(h = c(-1, 1), lty = 2)
dev.off()

volcano <- result_table
volcano$minusLog10Padj <- -log10(volcano$padj)
finite_y <- volcano$minusLog10Padj[is.finite(volcano$minusLog10Padj)]
if (length(finite_y)) {
  volcano$minusLog10Padj[is.infinite(volcano$minusLog10Padj)] <-
    max(finite_y) + 1
}
volcano <- volcano[is.finite(volcano$minusLog10Padj) &
                     is.finite(volcano$log2FC_shrunken), , drop = FALSE]
p_volcano <- ggplot(volcano,
                    aes(x = log2FC_shrunken, y = minusLog10Padj,
                        colour = Regulation)) +
  geom_point(alpha = 0.6, size = 1.3) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(x = "Shrunken log2 fold change (P / A)",
       y = expression(-log[10](adjusted~P)), colour = "Regulation") +
  theme_classic(base_size = 12)
ggsave(file.path(outdir, "volcano.pdf"), p_volcano, width = 8, height = 6)
ggsave(file.path(outdir, "volcano.png"), p_volcano,
       width = 8, height = 6, dpi = 350)

# VST for downstream DEG plots uses the fitted design (not blind QC).
vsd <- vst(dds, blind = FALSE)
saveRDS(vsd, file.path(outdir, "vsd_downstream.rds"))
if (nrow(DEGs) >= 2L) {
  top_genes <- head(DEGs$Geneid, 50L)
  h <- assay(vsd)[top_genes, , drop = FALSE]
  h <- t(scale(t(h)))
  h <- h[rowSums(!is.finite(h)) == 0, , drop = FALSE]
  if (nrow(h) >= 2L) {
    ann <- data.frame(Condition = factor(as.character(dds$condition),
                                         levels = c("A", "P")))
    rownames(ann) <- colnames(h)
    pdf(file.path(outdir, "DEG_top50_heatmap.pdf"), width = 10, height = 11)
    pheatmap(h, annotation_col = ann, fontsize_row = 6, fontsize_col = 8,
             border_color = NA, main = "Top 50 DEGs (row Z-score)")
    dev.off()
    png(file.path(outdir, "DEG_top50_heatmap.png"), width = 3000,
        height = 3300, res = 300)
    pheatmap(h, annotation_col = ann, fontsize_row = 6, fontsize_col = 8,
             border_color = NA, main = "Top 50 DEGs (row Z-score)")
    dev.off()
  }
}

capture.output(sessionInfo(), file = file.path(outdir, "sessionInfo_DESeq2.txt"))
cat("=====================================================\n")
cat("DESeq2 differential expression analysis complete\n")
cat("Comparison: P vs A (positive LFC = higher in P)\n")
cat("Samples:", ncol(dds), "; tested genes:", nrow(result_table), "\n")
cat("DEGs:", nrow(DEGs), "; Up in P:", nrow(UP),
    "; Up in A:", nrow(DOWN), "\n")
cat("Genes with NA padj:", sum(is.na(result_table$padj)), "\n")
cat("Cook's cutoff:", format(cooks_cutoff, digits = 5), "\n")
cat("Automatically replaced counts:", total_replaced, "\n")
cat("Output:", outdir, "\n")
cat("=====================================================\n")
