#!/usr/bin/env Rscript
# =====================================================================
# Zostera marina: Zmar_015731 (SAPK7) expression, excluding A05
# Sensitivity analysis: refit DESeq2 across ALL retained genes and 20 samples
# A01-A04,A06-A11 = Annual (n=10); P01-P10 = Perennial (n=10)
# Contrast: P vs A; positive log2FC = higher in Perennial
# Input:  previously fitted 21-sample DESeq2_dds.rds
# Output: separate 20-sample model, tables, Mean+SEM+sample-point plot
# Does not modify the original 21-sample DESeq2 results.
# =====================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(apeglm)
  library(ggplot2)
})

GENE <- "Zmar_015731"
EXCLUDE <- "A05"
WORK <- path.expand(Sys.getenv("WORK_DIR", "~/03_SouthKorea_article/flower"))
INPUT_RDS <- file.path(WORK, "07_DESeq2", "02_DEG", "DESeq2_dds.rds")
OUTDIR <- file.path(WORK, "07_DESeq2", "03_candidate_genes", GENE, "without_A05")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)

write_tsv <- function(x, f) {
  write.table(x, file = f, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = TRUE, na = "NA")
}
fmt_p <- function(x) {
  if (is.na(x)) return("NA")
  if (x < 1e-4) return("<0.0001")
  formatC(x, format = "f", digits = 4)
}
p_stars <- function(x) {
  if (is.na(x)) return("FDR unavailable")
  if (x < 1e-4) return("****")
  if (x < 1e-3) return("***")
  if (x < 1e-2) return("**")
  if (x < 0.05) return("*")
  "ns"
}

message("[1/6] Read existing fitted 21-sample DESeq2 object")
if (!file.exists(INPUT_RDS)) stop("Missing fitted DESeq2 object: ", INPUT_RDS)
dds21 <- readRDS(INPUT_RDS)
expected21 <- c(sprintf("A%02d", 1:11), sprintf("P%02d", 1:10))
if (ncol(dds21) != 21L || !setequal(colnames(dds21), expected21)) {
  stop("Expected exactly 21 samples A01-A11 and P01-P10 in DESeq2_dds.rds")
}
if (!("condition" %in% names(colData(dds21)))) stop("Missing condition in DESeq2 colData")
if (any((substr(colnames(dds21), 1, 1) == "A") !=
        (as.character(dds21$condition) == "A")) ||
    any((substr(colnames(dds21), 1, 1) == "P") !=
        (as.character(dds21$condition) == "P"))) {
  stop("Sample names and metadata groups do not match")
}
if (!(GENE %in% rownames(dds21))) {
  stop("Gene ", GENE, " absent from fitted model (possibly filtered out).")
}
if (!("condition_P_vs_A" %in% resultsNames(dds21))) {
  stop("The 21-sample model has no condition_P_vs_A coefficient; check the original fit")
}

# Original 21-sample model statistics, used ONLY as a sensitivity comparator.
res21 <- results(dds21, contrast = c("condition", "P", "A"), alpha = 0.05)
row21 <- res21[GENE, ]
old_sample <- data.frame(
  Sample = colnames(dds21),
  Condition = as.character(dds21$condition),
  Normalized_count = as.numeric(counts(dds21, normalized = TRUE)[GENE, ]),
  stringsAsFactors = FALSE
)
old_cooks_A05 <- NA_real_
if ("cooks" %in% assayNames(dds21)) {
  old_cooks_A05 <- as.numeric(assays(dds21)[["cooks"]][GENE, EXCLUDE])
}

message("[2/6] Remove A05 and REBUILD 20-sample model from original raw counts")
# counts(dds21) stores ORIGINAL integer counts (not replaceCounts).
expected20 <- expected21[expected21 != EXCLUDE]
raw20 <- counts(dds21, normalized = FALSE)[, expected20, drop = FALSE]
md20 <- as.data.frame(colData(dds21))[expected20, , drop = FALSE]
md20$condition <- factor(as.character(md20$condition), levels = c("A", "P"))
if (!identical(colnames(raw20), rownames(md20))) stop("Count/metadata order mismatch")
if (!identical(as.integer(table(md20$condition)), c(10L, 10L))) {
  stop("Expected A=10 and P=10 after excluding A05")
}

dds20 <- DESeqDataSetFromMatrix(countData = raw20,
                                colData = md20,
                                design = ~ condition)
# Re-apply original QC prefilter rule after sample removal.
min_n <- as.integer(min(table(dds20$condition)))  # 10
keep <- rowSums(counts(dds20) >= 10L) >= min_n
if (!any(keep)) stop("No genes survived count>=10 in >=10 samples")
if (!keep[match(GENE, rownames(dds20))]) stop(GENE, " filtered out after A05 removal")
genes_before <- nrow(dds20)
dds20 <- dds20[keep, ]
message("Genes retained: ", nrow(dds20), "/", genes_before,
        "; A=", sum(dds20$condition=="A"), ", P=", sum(dds20$condition=="P"))

# Recalculate size factors, dispersions, Wald tests and default Cook handling.
# Never manually delete A05 only in the plotted points while recycling its old FDR.
message("[3/6] Run DESeq2 on ALL retained genes (20-sample refit)")
dds20 <- DESeq(dds20)
coef20 <- "condition_P_vs_A"
if (!(coef20 %in% resultsNames(dds20))) {
  stop("Missing expected coefficient after refit: ", coef20)
}
res20 <- results(dds20, contrast = c("condition", "P", "A"), alpha = 0.05)
res20_shrink <- lfcShrink(dds20, coef = coef20, type = "apeglm")
row20 <- res20[GENE, ]
row20_shrink <- res20_shrink[GENE, ]
saveRDS(dds20, file.path(OUTDIR, "DESeq2_dds_without_A05.rds"))

# Save full-gene table to make the multiple-testing universe transparent.
all_res <- data.frame(
  Geneid = rownames(res20),
  baseMean = res20$baseMean,
  log2FC_raw_P_vs_A = res20$log2FoldChange,
  lfcSE_raw = res20$lfcSE,
  stat = res20$stat,
  pvalue = res20$pvalue,
  padj = res20$padj,
  log2FC_apeglm_P_vs_A = res20_shrink$log2FoldChange,
  stringsAsFactors = FALSE
)
all_res <- all_res[order(all_res$padj, na.last = TRUE), , drop = FALSE]
write_tsv(all_res, file.path(OUTDIR, "DESeq2_without_A05_all_genes.tsv"))

message("[4/6] Export normalized counts, group summary and sensitivity comparison")
norm20 <- counts(dds20, normalized = TRUE)[GENE, expected20]
raw_gene20 <- counts(dds20, normalized = FALSE)[GENE, expected20]
sample_df <- data.frame(
  Sample = expected20,
  Condition = as.character(dds20$condition[match(expected20, colnames(dds20))]),
  Group = ifelse(startsWith(expected20, "A"), "Annual", "Perennial"),
  Raw_count = as.integer(raw_gene20),
  Normalized_count = as.numeric(norm20),
  stringsAsFactors = FALSE
)
sample_df$Group <- factor(sample_df$Group, levels = c("Annual", "Perennial"))
write_tsv(sample_df, file.path(OUTDIR, paste0(GENE, "_without_A05_sample_expression.tsv")))

group_stat <- function(g) {
  z <- sample_df$Normalized_count[sample_df$Group == g]
  data.frame(Group = g, N = length(z), Mean = mean(z), SD = sd(z),
             SEM = sd(z)/sqrt(length(z)), Median = median(z),
             Min = min(z), Max = max(z), stringsAsFactors = FALSE)
}
group_df <- rbind(group_stat("Annual"), group_stat("Perennial"))
group_df$Group <- factor(group_df$Group, levels = c("Annual", "Perennial"))
write_tsv(group_df, file.path(OUTDIR, paste0(GENE, "_without_A05_group_summary.tsv")))

comparison <- data.frame(
  Dataset = c("All_21", "Without_A05_20"),
  Annual_n = c(11, 10),
  Perennial_n = c(10, 10),
  Genes_tested = c(nrow(dds21), nrow(dds20)),
  Annual_mean_normalized = c(mean(old_sample$Normalized_count[old_sample$Condition == "A"]), group_df$Mean[1]),
  Perennial_mean_normalized = c(mean(old_sample$Normalized_count[old_sample$Condition == "P"]), group_df$Mean[2]),
  log2FC_raw_P_vs_A = c(as.numeric(row21$log2FoldChange), as.numeric(row20$log2FoldChange)),
  pvalue = c(as.numeric(row21$pvalue), as.numeric(row20$pvalue)),
  padj = c(as.numeric(row21$padj), as.numeric(row20$padj)),
  stringsAsFactors = FALSE
)
write_tsv(comparison, file.path(OUTDIR, paste0(GENE, "_21_vs_20_sensitivity.tsv")))
stat_df <- data.frame(
  Geneid = GENE,
  Contrast = "Perennial_vs_Annual",
  N_Annual = 10,
  N_Perennial = 10,
  baseMean = as.numeric(row20$baseMean),
  log2FC_raw = as.numeric(row20$log2FoldChange),
  log2FC_apeglm = as.numeric(row20_shrink$log2FoldChange),
  pvalue = as.numeric(row20$pvalue),
  padj = as.numeric(row20$padj),
  Significance = p_stars(as.numeric(row20$padj)),
  Old_A05_Cooks_distance = old_cooks_A05,
  stringsAsFactors = FALSE
)
write_tsv(stat_df, file.path(OUTDIR, paste0(GENE, "_without_A05_DESeq2_statistics.tsv")))

message("[5/6] Draw mean +/- SEM bars and all 20 individual points")
padj20 <- as.numeric(row20$padj)
label <- if (is.na(padj20)) "FDR unavailable" else {
  paste0(p_stars(padj20), "  (FDR = ", fmt_p(padj20), ")")
}
peak <- max(c(sample_df$Normalized_count, group_df$Mean+group_df$SEM), na.rm=TRUE)
peak <- max(peak, 1)
bracket_y <- peak * 1.12
bracket_h <- peak * 0.035
text_y <- peak * 1.23
plot_top <- peak * 1.40
plot_col <- c("Annual" = "#E0A371", "Perennial" = "#6D9DC4")

fig <- ggplot() +
  geom_col(data = group_df,
           aes(x = Group, y = Mean, fill = Group),
           width = 0.58, color = "black", linewidth = 0.35, alpha = 0.90) +
  geom_errorbar(data = group_df,
                aes(x = Group, ymin = pmax(0, Mean-SEM), ymax = Mean+SEM),
                width = 0.16, linewidth = 0.75) +
  geom_point(data = sample_df,
             aes(x = Group, y = Normalized_count, color = Group),
             position = position_jitter(width = 0.10, height = 0, seed = 20261120),
             shape = 21, fill = "white", size = 3.0, stroke = 1.05) +
  annotate("segment", x = 1, xend = 1, y = bracket_y-bracket_h,
           yend = bracket_y, linewidth = 0.55) +
  annotate("segment", x = 1, xend = 2, y = bracket_y,
           yend = bracket_y, linewidth = 0.55) +
  annotate("segment", x = 2, xend = 2, y = bracket_y-bracket_h,
           yend = bracket_y, linewidth = 0.55) +
  annotate("text", x = 1.5, y = text_y, label = label,
           fontface = "bold", size = 4.0) +
  scale_fill_manual(values = plot_col, guide = "none") +
  scale_color_manual(values = plot_col, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0))) +
  coord_cartesian(ylim = c(0, plot_top), clip = "off") +
  labs(title = GENE, x = NULL,
       y = "Normalized read counts (DESeq2 size factors)",
       caption = "Bars = mean; error bars = SEM; points = biological replicates.\nA05 excluded; DESeq2 refitted across all genes (P vs A); BH-adjusted p-value.") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, size = 16),
        axis.text.x = element_text(size = 12, color = "black"),
        axis.text.y = element_text(size = 10, color = "black"),
        axis.title.y = element_text(size = 11),
        plot.caption = element_text(size = 8.2, hjust = 0, color = "#555555",
                                    margin = margin(t = 12)),
        plot.margin = margin(t = 12, r = 15, b = 10, l = 10))

png_out <- file.path(OUTDIR, paste0(GENE, "_Annual_vs_Perennial_without_A05.png"))
pdf_out <- file.path(OUTDIR, paste0(GENE, "_Annual_vs_Perennial_without_A05.pdf"))
ggsave(png_out, fig, width = 5.8, height = 5.6, dpi = 600, bg = "white")
ggsave(pdf_out, fig, width = 5.8, height = 5.6,
       device = grDevices::pdf, useDingbats = FALSE, bg = "white")

writeLines(c(
  paste0("Gene: ", GENE),
  "A=Annual, P=Perennial; excluded A05 (Annual).",
  "Primary 21-sample DESeq2 model remains untouched.",
  "20-sample model: rebuilt from ORIGINAL integer counts of the original fitted dds.",
  "Across all retained genes: count >=10 in at least 10 of 20 samples.",
  "DESeq2 design=~condition, reference=A, contrast=P vs A.",
  "DESeq() rerun to reestimate normalization, dispersions and Wald statistics.",
  "Results(alpha=.05) recalculates BH padj across all tested genes.",
  "apeglm shrinkage is used for effect-size reporting, NOT for figure significance.",
  "Plot values: size-factor-normalized ORIGINAL count observations from 20-sample model.",
  "Error bar: SEM; statistical annotation: DESeq2 Wald-test BH-adjusted p-value.",
  "Sensitivity analyses should be reported transparently; exclusion requires independent QC grounds.",
  paste0("R run date: ", as.character(Sys.time()))
), con = file.path(OUTDIR, "analysis_methods.txt"))
capture.output(sessionInfo(), file=file.path(OUTDIR, "sessionInfo.txt"))
message("[6/6] Finished. Output: ", OUTDIR)
print(comparison)
print(stat_df)
print(group_df)
