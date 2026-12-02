#!/usr/bin/env Rscript
# Zostera marina lowlight: three pairwise Wald tests with apeglm shrinkage.
# Run QC first and review its results. EXCLUDE_SAMPLE=LL25_04 is optional.
# Same filtering/significance definitions and Cook's handling as the reference.
suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(ggplot2)
  library(pheatmap)
})
WORK <- path.expand("~/03_SouthKorea_article/lowlight")
exclude <- Sys.getenv("EXCLUDE_SAMPLE", "")
if (!exclude %in% c("", "LL25_04")) stop("EXCLUDE_SAMPLE must be empty or LL25_04")
run_dir <- file.path(WORK, "09_DESeq2")
if (nzchar(exclude)) run_dir <- file.path(run_dir, "sensitivity_without_LL25_04")
qc_dir <- file.path(run_dir, "01_QC")
outdir <- file.path(run_dir, "02_DEG")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
unlink(file.path(outdir, "DEG_OK"))
if (!file.exists(file.path(qc_dir, "QC_OK"))) stop("Run the matching QC script first")
dds_file <- file.path(qc_dir, "dds_QC.rds")
dds0 <- readRDS(dds_file)
expected_samples <- c(sprintf("LL25_%02d", 1:10), sprintf("LL60_%02d", 1:10),
                      sprintf("HL150_%02d", 1:12))
if (nzchar(exclude)) expected_samples <- setdiff(expected_samples, exclude)
condition_levels <- c("HL150", "LL60", "LL25")
stopifnot(identical(colnames(dds0), expected_samples),
          identical(as.character(dds0$condition), sub("_[0-9]+$", "", expected_samples)))
stopifnot(identical(all.vars(design(dds0)), "condition"))
write_tsv <- function(x, path, row_names = FALSE, col_names = TRUE) {
  write.table(x, file = path, sep = "\t", quote = FALSE,
              row.names = row_names, col.names = col_names, na = "NA")
}
# Separate full fits preserve DESeq2's default replacement/refit behavior for
# each reference level. Both use ALL retained samples, not pairwise subsets.
fit_model <- function(ref) {
  x <- dds0
  x$condition <- relevel(factor(as.character(x$condition), levels = condition_levels), ref = ref)
  DESeq(x, test = "Wald", minReplicatesForReplace = 7)
}
# Original Cook's diagnostics, performed for each reference-level fit.
audit_cooks <- function(dds, outdir) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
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
  cooks_long$Condition <- factor(as.character(dds$condition[match(cooks_long$Sample, colnames(dds))]), levels = condition_levels)
  cooks_long$Sample <- factor(cooks_long$Sample, levels = colnames(dds))
  cooks_long$log10_Cooks_plus_1 <- log10(cooks_long$Cooks + 1)
  p_cooks <- ggplot(cooks_long, aes(x = Sample, y = log10_Cooks_plus_1,
                                    fill = Condition)) +
    geom_boxplot(outlier.size = 0.35) +
    geom_hline(yintercept = log10(cooks_cutoff + 1), linetype = "dashed") +
    labs(x = NULL, y = "log10(Cook's distance + 1)") +
    theme_classic(base_size = 11) +
    theme(axis.text.x = element_text(angle = 60, hjust = 1))
  ggsave(file.path(outdir, "Cooks_distance_boxplot.pdf"), p_cooks,
         width = 13, height = 6)
  ggsave(file.path(outdir, "Cooks_distance_boxplot.png"), p_cooks,
         width = 13, height = 6, dpi = 350)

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
                                           levels = condition_levels))
      rownames(ann) <- colnames(h)
      pdf(file.path(outdir, "Cooks_distance_top50_heatmap.pdf"),
          width = 10, height = 11)
      pheatmap(h, annotation_col = ann, fontsize_row = 6,
               border_color = NA, main = "Top genes by Cook's distance")
      dev.off()
    }
  }

  list(gene_cooks = gene_cooks, cutoff = cooks_cutoff,
       genes_above = sum(gene_n_above > 0), total_replaced = total_replaced)
}

message("Fitting all retained samples with HL150 as reference")
dds <- fit_model("HL150")
saveRDS(dds, file.path(outdir, "DESeq2_dds.rds"))
writeLines(resultsNames(dds), file.path(outdir, "DESeq2_coefficients.txt"))
qc_main <- audit_cooks(dds, outdir)
message("Refitting all retained samples with LL60 as reference for apeglm")
dds_LL60 <- fit_model("LL60")
alt_dir <- file.path(outdir, "model_ref_LL60")
dir.create(alt_dir, recursive = TRUE, showWarnings = FALSE)
saveRDS(dds_LL60, file.path(alt_dir, "DESeq2_dds_ref_LL60.rds"))
writeLines(resultsNames(dds_LL60), file.path(alt_dir, "DESeq2_coefficients.txt"))
qc_alt <- audit_cooks(dds_LL60, alt_dir)

# Normalized counts and downstream VST are exported from the main fit.
norm <- counts(dds, normalized = TRUE)
write_tsv(data.frame(Geneid = rownames(norm), as.data.frame(norm), check.names = FALSE),
          file.path(outdir, "normalized_counts.tsv"))
vsd <- varianceStabilizingTransformation(dds, blind = FALSE)
saveRDS(vsd, file.path(outdir, "vsd_downstream.rds"))
write_tsv(data.frame(Geneid = rownames(vsd), as.data.frame(assay(vsd)), check.names = FALSE),
          file.path(outdir, "VST_matrix.tsv"))
pdf(file.path(outdir, "dispersion_plot.pdf"), width = 7, height = 6)
plotDispEsts(dds)
dev.off()

run_contrast <- function(fit, audit, numerator, denominator) {
  comparison <- paste(numerator, "vs", denominator, sep = "_")
  dest <- file.path(outdir, comparison)
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  coef_name <- paste0("condition_", numerator, "_vs_", denominator)
  if (!coef_name %in% resultsNames(fit)) stop("Missing coefficient: ", coef_name)
  # The unshrunken Wald test is for LFC=0; shrinkage is used for effect-size filtering.
  res_raw <- results(fit, name = coef_name, alpha = 0.05)
  res_shrink <- lfcShrink(fit, coef = coef_name, res = res_raw, type = "apeglm")
  stopifnot(identical(rownames(res_raw), rownames(res_shrink)))
  tab <- data.frame(Geneid = rownames(res_raw), baseMean = res_raw$baseMean,
                    log2FC_raw = res_raw$log2FoldChange, lfcSE_raw = res_raw$lfcSE,
                    stat = res_raw$stat, pvalue = res_raw$pvalue, padj = res_raw$padj,
                    log2FC_shrunken = res_shrink$log2FoldChange,
                    lfcSE_shrunken = res_shrink$lfcSE, stringsAsFactors = FALSE)
  gc <- audit$gene_cooks
  j <- match(tab$Geneid, gc$Geneid)
  tab$Max_Cooks <- gc$Max_Cooks[j]
  tab$N_samples_Cooks_above_cutoff <- gc$N_samples_above_cutoff[j]
  tab$Sample_with_max_Cooks <- gc$Sample_with_max_Cooks[j]
  tab$Regulation <- "NS"
  valid <- is.finite(tab$padj) & is.finite(tab$log2FC_shrunken)
  tab$Regulation[!valid] <- "Not_evaluated"
  sig <- valid & tab$padj < 0.05
  tab$Regulation[sig & tab$log2FC_shrunken >= 1] <- "Up"
  tab$Regulation[sig & tab$log2FC_shrunken <= -1] <- "Down"
  tab <- tab[order(tab$padj, na.last = TRUE), , drop = FALSE]
  up <- tab[tab$Regulation == "Up", , drop = FALSE]
  down <- tab[tab$Regulation == "Down", , drop = FALSE]
  deg <- tab[tab$Regulation %in% c("Up", "Down"), , drop = FALSE]
  write_tsv(tab, file.path(dest, "DESeq2_all_results.tsv"))
  write_tsv(deg, file.path(dest, "DESeq2_DEGs.tsv"))
  write_tsv(up, file.path(dest, paste0("DESeq2_upregulated_in_", numerator, ".tsv")))
  write_tsv(down, file.path(dest, paste0("DESeq2_upregulated_in_", denominator, ".tsv")))
  # GSEA: include all valid Wald statistics with valid p-values, including
  # independently filtered genes with padj=NA. Exclude Cook-filtered pvalue=NA.
  rank <- tab[is.finite(tab$stat) & is.finite(tab$pvalue), c("Geneid", "stat")]
  rank <- rank[order(-rank$stat, rank$Geneid), , drop = FALSE]
  write_tsv(rank, file.path(dest, "GSEA_Wald_rank.tsv"))
  write_tsv(rank, file.path(dest, "GSEA_Wald_rank.rnk"), col_names = FALSE)
  summary <- data.frame(Comparison = comparison, Numerator = numerator, Denominator = denominator,
    Samples_numerator = sum(fit$condition == numerator), Samples_denominator = sum(fit$condition == denominator),
    Total_model_samples = ncol(fit), Genes_after_prefilter = nrow(tab),
    Genes_with_valid_pvalue = sum(is.finite(tab$pvalue)), Genes_with_valid_padj = sum(is.finite(tab$padj)),
    Genes_with_padj_NA = sum(is.na(tab$padj)), Genes_with_pvalue_NA = sum(is.na(tab$pvalue)),
    Significant_DEGs = nrow(deg), Up_in_numerator = nrow(up), Down_in_numerator = nrow(down),
    Not_evaluated = sum(!valid), Padj_threshold = 0.05, Abs_shrunken_log2FC_threshold = 1,
    Cooks_default_cutoff = audit$cutoff, Genes_any_Cooks_above_cutoff = audit$genes_above,
    Total_automatically_replaced_counts = audit$total_replaced)
  write_tsv(summary, file.path(dest, "DEG_summary.tsv"))
  pdf(file.path(dest, "MA_plot.pdf"), width = 7.5, height = 6)
  plotMA(res_shrink, alpha = 0.05, ylim = c(-6, 6), main = comparison)
  abline(h = c(-1, 1), lty = 2)
  dev.off()
  volcano <- tab[tab$Regulation != "Not_evaluated", , drop = FALSE]
  # Avoid infinite y for adjusted p-values underflowing to zero.
  volcano$minusLog10Padj <- -log10(pmax(volcano$padj, .Machine$double.xmin))
  volcano$Regulation <- factor(volcano$Regulation, levels = c("Down", "NS", "Up"))
  pv <- ggplot(volcano, aes(log2FC_shrunken, minusLog10Padj, colour = Regulation)) +
    geom_point(alpha = 0.65, size = 1.3) +
    scale_colour_manual(values = c(Down = "#3675A9", NS = "#B0B0B0", Up = "#C94841"), drop = FALSE) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    labs(title = comparison, x = paste0("Shrunken log2 fold change (", numerator, " / ", denominator, ")"),
         y = expression(-log[10](adjusted~P))) + theme_classic(base_size = 12)
  ggsave(file.path(dest, "volcano.pdf"), pv, width = 8, height = 6)
  ggsave(file.path(dest, "volcano.png"), pv, width = 8, height = 6, dpi = 350)
  if (nrow(deg) >= 2L) {
    # Show all 3 groups in heatmaps, using common VST values for comparability.
    h <- assay(vsd)[head(deg$Geneid, 50L), , drop = FALSE]
    h <- t(scale(t(h)))
    h <- h[rowSums(!is.finite(h)) == 0, , drop = FALSE]
    if (nrow(h) >= 2L) {
      ann <- data.frame(Condition = factor(as.character(dds$condition), levels = condition_levels))
      rownames(ann) <- colnames(h)
      for (ext in c("pdf", "png")) {
        pheatmap(h, annotation_col = ann, fontsize_row = 6, fontsize_col = 8,
                 border_color = NA, main = paste(comparison, "top DEGs (row Z-score)"),
                 filename = file.path(dest, paste0("DEG_top50_heatmap.", ext)), width = 12, height = 11)
      }
    }
  }
  message(comparison, ": ", nrow(deg), " DEGs; Up=", nrow(up), "; Down=", nrow(down))
  summary
}
summaries <- rbind(run_contrast(dds, qc_main, "LL25", "HL150"),
                   run_contrast(dds, qc_main, "LL60", "HL150"),
                   run_contrast(dds_LL60, qc_alt, "LL25", "LL60"))
write_tsv(summaries, file.path(outdir, "DEG_summary_all_comparisons.tsv"))

# Optional omnibus LRT: full ~condition vs reduced ~1. No directional LFC claim.
# Run with RUN_LRT=1 (default) or RUN_LRT=0 to skip.
run_lrt <- Sys.getenv("RUN_LRT", "1")
if (!run_lrt %in% c("0", "1")) stop("RUN_LRT must be 0 or 1")
if (run_lrt == "1") {
  lrt_dir <- file.path(outdir, "LRT_light_effect")
  dir.create(lrt_dir, recursive = TRUE, showWarnings = FALSE)
  dds_lrt <- DESeq(dds0, test = "LRT", reduced = ~ 1, minReplicatesForReplace = 7)
  rr <- results(dds_lrt, alpha = 0.05)
  tt <- data.frame(Geneid = rownames(rr), baseMean = rr$baseMean, LRT_stat = rr$stat,
                   pvalue = rr$pvalue, padj = rr$padj)
  tt <- tt[order(tt$padj, na.last = TRUE), , drop = FALSE]
  write_tsv(tt, file.path(lrt_dir, "LRT_all_results.tsv"))
  significant <- tt[!is.na(tt$padj) & tt$padj < 0.05, , drop = FALSE]
  write_tsv(significant, file.path(lrt_dir, "LRT_significant_genes.tsv"))
  write_tsv(data.frame(Genes_after_prefilter = nrow(tt), Significant = nrow(significant),
                       Genes_with_padj_NA = sum(is.na(tt$padj))), file.path(lrt_dir, "LRT_summary.tsv"))
  saveRDS(dds_lrt, file.path(lrt_dir, "DESeq2_dds_LRT.rds"))
}

# If requested, compare against the completed 32-sample run on shared genes.
if (nzchar(exclude)) {
  main <- file.path(WORK, "09_DESeq2", "02_DEG")
  if (file.exists(file.path(main, "DEG_OK"))) {
    for (cmp in summaries$Comparison) {
      a <- read.delim(file.path(main, cmp, "DESeq2_all_results.tsv"), stringsAsFactors = FALSE)
      b <- read.delim(file.path(outdir, cmp, "DESeq2_all_results.tsv"), stringsAsFactors = FALSE)
      z <- merge(a[, c("Geneid", "log2FC_shrunken", "padj", "Regulation")],
                 b[, c("Geneid", "log2FC_shrunken", "padj", "Regulation")],
                 by = "Geneid", all = TRUE, suffixes = c("_all32", "_without04"))
      write_tsv(z, file.path(outdir, cmp, "sensitivity_comparison.tsv"))
    }
  } else message("Main 32-sample DEG run not available; skipping sensitivity comparison tables")
}
capture.output(sessionInfo(), file = file.path(outdir, "sessionInfo_DESeq2.txt"))
print(summaries)
writeLines("OK", file.path(outdir, "DEG_OK"))
cat("DESeq2 complete: ", outdir, "\n", sep = "")
