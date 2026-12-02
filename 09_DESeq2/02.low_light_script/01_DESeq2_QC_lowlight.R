#!/usr/bin/env Rscript
# ============================================================
# Zostera marina RNA-seq: expression-level quality control
# LL25 (n=10), LL60 (n=10), HL150 (n=12)
# Based on the supplied 01_DESeq2_QC.R example.
# Counts: lowlight/08_featureCounts/Zostera_marina_counts_matrix.tsv
# Outputs: lowlight/09_DESeq2/01_QC/
# ============================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(pheatmap)
  library(ggrepel)
})

WORK <- path.expand("~/03_SouthKorea_article/lowlight")
count_file <- file.path(WORK, "08_featureCounts", "Zostera_marina_counts_matrix.tsv")
metadata_file <- file.path(WORK, "08_featureCounts", "sample_metadata.tsv")
# The optional sensitivity run has separate output; never removes samples by default.
exclude <- Sys.getenv("EXCLUDE_SAMPLE", "")
if (!exclude %in% c("", "LL25_04")) stop("EXCLUDE_SAMPLE must be empty or LL25_04")
run_dir <- file.path(WORK, "09_DESeq2")
if (nzchar(exclude)) run_dir <- file.path(run_dir, "sensitivity_without_LL25_04")
outdir <- file.path(run_dir, "01_QC")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
unlink(file.path(outdir, "QC_OK"))
# A new QC run invalidates the previous downstream completion marker.
unlink(file.path(run_dir, "02_DEG", "DEG_OK"))

# Required biological sample order and experimental groups.
expected_samples <- c(sprintf("LL25_%02d", 1:10), sprintf("LL60_%02d", 1:10),
                      sprintf("HL150_%02d", 1:12))
expected_groups <- setNames(sub("_[0-9]+$", "", expected_samples), expected_samples)
condition_levels <- c("HL150", "LL60", "LL25")

write_tsv <- function(x, path, row_names = FALSE, col_names = TRUE) {
  write.table(x, file = path, sep = "\t", quote = FALSE,
              row.names = row_names, col.names = col_names, na = "NA")
}

# Read and strictly validate integer, nonnegative raw featureCounts.
if (!file.exists(count_file)) stop("Count matrix not found: ", count_file)
counts_df <- read.delim(count_file, header = TRUE, check.names = FALSE,
                        stringsAsFactors = FALSE)
if (!"Geneid" %in% names(counts_df)) stop("Missing Geneid column: ", count_file)
if (anyNA(counts_df$Geneid) || any(!nzchar(counts_df$Geneid))) {
  stop("Empty or NA Geneid detected")
}
if (anyDuplicated(counts_df$Geneid)) stop("Duplicated gene IDs detected")
if (!setequal(names(counts_df)[-1], expected_samples) || ncol(counts_df) != 33L) {
  stop("Count matrix must contain exactly the 32 expected samples")
}
rownames(counts_df) <- counts_df$Geneid
counts_df$Geneid <- NULL
counts_df <- counts_df[, expected_samples, drop = FALSE]
count_matrix <- as.matrix(counts_df)
suppressWarnings(storage.mode(count_matrix) <- "numeric")
if (anyNA(count_matrix) || any(!is.finite(count_matrix)) ||
    any(count_matrix < 0) || any(count_matrix != floor(count_matrix))) {
  stop("Counts must be finite, nonnegative integers: no rounding is performed")
}
if (any(count_matrix > .Machine$integer.max)) {
  stop("At least one count is larger than maximum R integer")
}
storage.mode(count_matrix) <- "integer"

# Metadata: accept sample/Sample and group/Group/condition/Condition.
# If missing, create it from the explicitly provided light-treatment sample IDs.
metadata <- data.frame(sample = expected_samples,
                       condition = unname(expected_groups[expected_samples]),
                       stringsAsFactors = FALSE)
if (file.exists(metadata_file)) {
  m <- read.delim(metadata_file, header = TRUE, check.names = FALSE,
                  stringsAsFactors = FALSE)
  sample_col <- intersect(c("sample", "Sample", "sample_id", "SampleID"), names(m))
  group_col <- intersect(c("condition", "Condition", "group", "Group"), names(m))
  if (!length(sample_col) || !length(group_col)) {
    stop("Metadata needs sample/Sample and condition/Group columns: ", metadata_file)
  }
  m <- m[, c(sample_col[1], group_col[1]), drop = FALSE]
  names(m) <- c("sample", "condition")
  m$sample <- trimws(as.character(m$sample))
  m$condition <- trimws(as.character(m$condition))
  if (anyDuplicated(m$sample) || !setequal(m$sample, expected_samples) || nrow(m) != 32) {
    stop("Metadata sample IDs differ from the 32 input samples")
  }
  m <- m[match(expected_samples, m$sample), , drop = FALSE]
  if (!identical(as.character(m$condition), unname(expected_groups[expected_samples]))) {
    stop("Metadata groups must match LL25, LL60 and HL150 sample IDs")
  }
  metadata <- m
} else {
  message("Metadata absent; constructing metadata from light-treatment sample IDs: ", metadata_file)
}
metadata$condition <- factor(metadata$condition, levels = condition_levels)
rownames(metadata) <- metadata$sample
# Validate the full input before any explicit sample exclusion.
stopifnot(identical(colnames(count_matrix), rownames(metadata)))
if (nzchar(exclude)) {
  expected_samples <- setdiff(expected_samples, exclude)
  count_matrix <- count_matrix[, expected_samples, drop = FALSE]
  metadata <- metadata[expected_samples, , drop = FALSE]
}
stopifnot(identical(colnames(count_matrix), rownames(metadata)))
writeLines(if (nzchar(exclude)) exclude else "NONE", file.path(outdir, "excluded_samples.txt"))
write_tsv(metadata[, c("sample", "condition")], file.path(outdir, "metadata.tsv"))

cat("Samples by condition:\n")
print(table(metadata$condition))
cat("Genes before filtering:", nrow(count_matrix), "\n")

dds <- DESeqDataSetFromMatrix(countData = count_matrix,
                              colData = metadata, design = ~ condition)
# Main run: >=10 counts in >=10 samples. Keep the same rule in sensitivity run.
min_group <- min(table(dds$condition))
min_samples <- 10L
keep <- rowSums(counts(dds) >= 10) >= min_samples
if (!any(keep)) stop("No genes passed count >=10 in >=10 samples")
filter_summary <- data.frame(
  Filter = "count>=10_in_at_least_10_samples",
  Smallest_group_n = as.integer(min_group),
  Min_samples_required = min_samples,
  Genes_before = nrow(dds),
  Genes_retained = sum(keep),
  Genes_removed = sum(!keep)
)
write_tsv(filter_summary, file.path(outdir, "gene_filter_summary.tsv"))
write_tsv(data.frame(Geneid = rownames(count_matrix),
                     Passed_filter = keep, check.names = FALSE),
          file.path(outdir, "gene_filter_status.tsv"))
dds <- dds[keep, ]
write_tsv(data.frame(Geneid = rownames(dds), as.data.frame(counts(dds)),
                     check.names = FALSE),
          file.path(outdir, "filtered_gene_counts.tsv"))

# Size factor estimation is only for QC / normalization, not for count modeling input.
dds <- estimateSizeFactors(dds)
sf <- sizeFactors(dds)
names(sf) <- colnames(dds)
write_tsv(data.frame(Sample = names(sf),
                     Condition = as.character(metadata[names(sf), "condition"]),
                     SizeFactor = as.numeric(sf)),
          file.path(outdir, "size_factors.tsv"))

# Blind VST is deliberately used for exploratory QC before accepting group effects.
# Full VST avoids the nsub=1000 limitation of vst() in small filtered datasets.
vsd_blind <- varianceStabilizingTransformation(dds, blind = TRUE)
saveRDS(vsd_blind, file.path(outdir, "vsd_blind.rds"))
saveRDS(dds, file.path(outdir, "dds_QC.rds"))

pca_data <- plotPCA(vsd_blind, intgroup = "condition",
                    ntop = min(500L, nrow(vsd_blind)), returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"), 2)
pca_out <- data.frame(Sample = rownames(pca_data), pca_data,
                      check.names = FALSE, row.names = NULL)
write_tsv(pca_out, file.path(outdir, "PCA_coordinates.tsv"))

p_pca <- ggplot(pca_data,
                aes(x = PC1, y = PC2, colour = condition, shape = condition,
                    label = name)) +
  geom_point(size = 3.5) +
  ggrepel::geom_text_repel(size = 3, max.overlaps = Inf, seed = 42,
                           show.legend = FALSE) +
  labs(x = sprintf("PC1 (%.2f%%)", percent_var[1]),
       y = sprintf("PC2 (%.2f%%)", percent_var[2]),
       colour = "Group", shape = "Group") +
  theme_classic(base_size = 12)
ggsave(file.path(outdir, "PCA_blind.pdf"), p_pca, width = 10, height = 7.5)
ggsave(file.path(outdir, "PCA_blind.png"), p_pca, width = 8.5,
       height = 6.5, dpi = 350)

vst_mat <- assay(vsd_blind)
sample_cor <- cor(vst_mat, method = "pearson")
write_tsv(sample_cor, file.path(outdir, "sample_correlation.tsv"),
          row_names = TRUE, col_names = NA)
annotation <- data.frame(Condition = metadata$condition)
rownames(annotation) <- rownames(metadata)

pdf(file.path(outdir, "sample_correlation.pdf"), width = 10, height = 9)
pheatmap(sample_cor, annotation_col = annotation, annotation_row = annotation,
         border_color = NA, fontsize = 8)
dev.off()
png(file.path(outdir, "sample_correlation.png"), width = 3000,
    height = 2700, res = 300)
pheatmap(sample_cor, annotation_col = annotation, annotation_row = annotation,
         border_color = NA, fontsize = 8)
dev.off()

sample_dist <- dist(t(vst_mat), method = "euclidean")
sample_dist_matrix <- as.matrix(sample_dist)
write_tsv(sample_dist_matrix, file.path(outdir, "sample_distance.tsv"),
          row_names = TRUE, col_names = NA)

pdf(file.path(outdir, "sample_distance.pdf"), width = 10, height = 9)
pheatmap(sample_dist_matrix, annotation_col = annotation,
         annotation_row = annotation, clustering_distance_rows = sample_dist,
         clustering_distance_cols = sample_dist, border_color = NA, fontsize = 8)
dev.off()
png(file.path(outdir, "sample_distance.png"), width = 3000,
    height = 2700, res = 300)
pheatmap(sample_dist_matrix, annotation_col = annotation,
         annotation_row = annotation, clustering_distance_rows = sample_dist,
         clustering_distance_cols = sample_dist, border_color = NA, fontsize = 8)
dev.off()

mean_cor <- vapply(seq_len(ncol(sample_cor)), function(i) {
  mean(sample_cor[i, -i], na.rm = TRUE)
}, numeric(1))
min_cor <- vapply(seq_len(ncol(sample_cor)), function(i) {
  min(sample_cor[i, -i], na.rm = TRUE)
}, numeric(1))

# Group-aware correlations distinguish treatment effects from sample outliers.
within_mean <- vapply(seq_len(ncol(sample_cor)), function(i) {
  j <- which(metadata$condition == metadata$condition[i] & seq_len(nrow(metadata)) != i)
  mean(sample_cor[i, j])
}, numeric(1))
within_min <- vapply(seq_len(ncol(sample_cor)), function(i) {
  j <- which(metadata$condition == metadata$condition[i] & seq_len(nrow(metadata)) != i)
  min(sample_cor[i, j])
}, numeric(1))
within_dist <- vapply(seq_len(ncol(sample_dist_matrix)), function(i) {
  j <- which(metadata$condition == metadata$condition[i] & seq_len(nrow(metadata)) != i)
  mean(sample_dist_matrix[i, j])
}, numeric(1))
# Library composition proxies (not direct measurements of library complexity).
if (any(colSums(count_matrix) == 0)) stop("Zero-count sample detected")
top_fraction <- function(k) apply(count_matrix, 2, function(x)
  sum(head(sort(x, decreasing = TRUE), k)) / sum(x))
expression_qc <- data.frame(
  Sample = expected_samples,
  Condition = as.character(metadata$condition),
  RawAssignedFragments = as.numeric(colSums(count_matrix)),
  FilteredFragments = as.numeric(colSums(counts(dds))),
  DetectedGenes_count_ge_1 = as.numeric(colSums(count_matrix >= 1)),
  DetectedGenes_count_ge_10 = as.numeric(colSums(count_matrix >= 10)),
  SizeFactor = unname(as.numeric(sf[expected_samples])),
  PC1 = pca_data[expected_samples, "PC1"],
  PC2 = pca_data[expected_samples, "PC2"],
  MeanPearsonCorrelation = mean_cor,
  MinimumPearsonCorrelation = min_cor,
  MeanWithinGroupPearson = within_mean,
  MinWithinGroupPearson = within_min,
  MeanWithinGroupEuclidean = within_dist,
  Top10_gene_count_pct = 100 * top_fraction(10L),
  Top100_gene_count_pct = 100 * top_fraction(100L),
  Zero_count_genes = colSums(count_matrix == 0),
  row.names = NULL
)
write_tsv(expression_qc, file.path(outdir, "expression_QC.tsv"))

# Explicit focus sample report; no automatic exclusion criterion.
focus <- expression_qc[expression_qc$Condition == "LL25", , drop = FALSE]
write_tsv(focus, file.path(outdir, "LL25_expression_QC.tsv"))
write_tsv(data.frame(Geneid = rownames(dds), as.data.frame(counts(dds, normalized = TRUE)),
                     check.names = FALSE), file.path(outdir, "normalized_counts_QC.tsv"))
# Store all labels and QC metrics; an optional sensitivity run is kept separate.
capture.output(sessionInfo(), file = file.path(outdir, "sessionInfo_QC.txt"))
cat("=====================================================\n")
cat("Expression QC finished\n")
cat("Samples:", ncol(dds), "\n"); print(table(dds$condition))
cat("Genes retained:", nrow(dds), "\n")
cat("Output:", outdir, "\n")
cat("Review PCA, correlations and library QC BEFORE DEG.\n")
writeLines("OK", file.path(outdir, "QC_OK"))
cat("=====================================================\n")
