#!/usr/bin/env Rscript
# ===========================================================================
# Zostera marina | Zmar_015731 (SAPK7 candidate)
# Annual (A01-A11) vs Perennial (P01-P10)
# Mean +/- SEM bars, individual normalized-count points, DESeq2 FDR annotation
# Uses saved DESeq2 model. If the DEG-stage model is missing, fits the saved
# QC-stage DESeqDataSet with exactly the same two-group design.
# ===========================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
})

GENE <- Sys.getenv("GENE_ID", "Zmar_015731")
WORK <- path.expand(Sys.getenv("WORK_DIR", "~/03_SouthKorea_article/flower"))
DEG_RDS <- file.path(WORK, "07_DESeq2", "02_DEG", "DESeq2_dds.rds")
QC_RDS  <- file.path(WORK, "07_DESeq2", "01_QC", "dds_QC.rds")
OUTDIR  <- file.path(WORK, "07_DESeq2", "03_candidate_genes", GENE)
dir.create(OUTDIR, recursive=TRUE, showWarnings=FALSE)

save_tsv <- function(x, path) {
  write.table(x, file=path, sep="\t", quote=FALSE, row.names=FALSE,
              na="NA", col.names=TRUE)
}

message("[1/5] Loading fitted DESeq2 data...")
if (file.exists(DEG_RDS)) {
  dds <- readRDS(DEG_RDS)
  source_type <- "Previously fitted DEG-stage DESeq2_dds.rds"
  if (!("WaldStatistic" %in% names(mcols(dds))) &&
      !("stat" %in% names(mcols(dds)))) {
    # Actual DESeq2 output uses 'WaldStatistic_*' columns; check via results().
    try_result <- try(results(dds, contrast=c("condition", "P", "A"),
                              alpha=0.05), silent=TRUE)
    if (inherits(try_result, "try-error")) {
      stop("DEG_RDS is not a fitted DESeq2 object. Please run 02_DESeq2_DEG first.")
    }
  }
} else if (file.exists(QC_RDS)) {
  message("No fitted DEG RDS found. Refitting ALL QC-retained genes with DESeq2 (not a single-gene t-test).")
  dds <- readRDS(QC_RDS)
  source_type <- "Refitted from QC-stage dds_QC.rds"
  dds$condition <- factor(as.character(dds$condition), levels=c("A", "P"))
  dds <- DESeq(dds)
  saveRDS(dds, file.path(OUTDIR, "DESeq2_dds_fitted_for_plot.rds"))
} else {
  stop(paste(
    "Cannot find a saved DESeq2 object. Run the earlier DESeq2 QC/DEG pipeline first.",
    "Expected:", DEG_RDS, "or", QC_RDS, sep="\n"))
}

if (!("condition" %in% colnames(as.data.frame(colData(dds))))) {
  stop("The DESeq2 object has no 'condition' metadata column.")
}
cond <- as.character(dds$condition)
if (!setequal(unique(cond), c("A", "P"))) {
  stop("Expected condition values exactly A and P; actual: ",
       paste(unique(cond), collapse=", "))
}

samples <- colnames(dds)
expected <- c(sprintf("A%02d", 1:11), sprintf("P%02d", 1:10))
if (length(samples) != 21L || !setequal(samples, expected)) {
  stop("Expected exactly A01-A11 and P01-P10 (21 samples); found: ",
       paste(samples, collapse=", "))
}
if (any((substr(samples, 1, 1) == "A") != (cond == "A"))) {
  stop("A/P sample IDs disagree with dds$condition. Check sample metadata.")
}
if (!(GENE %in% rownames(dds))) {
  close_ids <- grep(GENE, rownames(dds), fixed=TRUE, value=TRUE)
  stop("Gene '" , GENE, "' absent from the filtered DESeq2 object. ",
       "Check GTF Gene IDs and low-count filtering. Similar IDs: ",
       if (length(close_ids)) paste(head(close_ids, 12), collapse=", ") else "none",
       ". Do not claim a DESeq2 p-value without a valid fitted result.")
}

message("[2/5] Extracting original counts, normalized counts and p-values...")
raw_counts <- as.numeric(counts(dds, normalized=FALSE)[GENE, samples])
norm_counts <- as.numeric(counts(dds, normalized=TRUE)[GENE, samples])
if (any(!is.finite(norm_counts))) stop("Non-finite normalized counts; check DESeq2 size factors.")

res <- results(dds, contrast=c("condition", "P", "A"), alpha=0.05)
gene_res <- res[GENE, ]
pvalue <- as.numeric(gene_res$pvalue)
padj <- as.numeric(gene_res$padj)
log2fc <- as.numeric(gene_res$log2FoldChange)
base_mean <- as.numeric(gene_res$baseMean)

# Optional: take the shrunken effect-size value from the previous pipeline.
all_results <- file.path(WORK, "07_DESeq2", "02_DEG", "DESeq2_all_results.tsv")
lfc_shrunken <- NA_real_
if (file.exists(all_results)) {
  tab <- read.delim(all_results, check.names=FALSE, stringsAsFactors=FALSE)
  if (all(c("Geneid", "log2FC_shrunken") %in% colnames(tab))) {
    hit <- which(tab$Geneid == GENE)
    if (length(hit) == 1) lfc_shrunken <- suppressWarnings(as.numeric(tab$log2FC_shrunken[hit]))
  }
}

sample_df <- data.frame(
  Sample=samples,
  Condition=cond,
  Group=factor(ifelse(cond=="A", "Annual", "Perennial"),
               levels=c("Annual", "Perennial")),
  Raw_count=raw_counts,
  Normalized_count=norm_counts,
  stringsAsFactors=FALSE
)
sample_df <- sample_df[match(expected, sample_df$Sample), , drop=FALSE]
set.seed(20261120)
sample_df$X <- ifelse(sample_df$Group == "Annual", 1, 2)
sample_df$X_jitter <- sample_df$X + runif(nrow(sample_df), -0.115, 0.115)

one_group <- function(g) {
  z <- sample_df$Normalized_count[sample_df$Group == g]
  data.frame(Group=g, N=length(z), Mean=mean(z), SD=sd(z),
             SEM=sd(z)/sqrt(length(z)), Median=median(z), Min=min(z), Max=max(z),
             stringsAsFactors=FALSE)
}
group_df <- rbind(one_group("Annual"), one_group("Perennial"))
group_df$Group <- factor(group_df$Group, levels=c("Annual", "Perennial"))
group_df$X <- c(1, 2)

p_label <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 1e-4) return("< 0.0001")
  formatC(p, digits=3, format="fg", flag="#")
}
stars <- if (is.na(padj)) "FDR unavailable" else if (padj < 0.0001) "****" else if (padj < 0.001) "***" else if (padj < 0.01) "**" else if (padj < 0.05) "*" else "ns"
sig_label <- if (is.na(padj)) "DESeq2 FDR = NA" else paste0(stars, "  (FDR = ", p_label(padj), ")")

stat_df <- data.frame(
  Geneid=GENE,
  Contrast="Perennial_vs_Annual",
  N_Annual=sum(cond=="A"), N_Perennial=sum(cond=="P"),
  baseMean=base_mean,
  log2FC_raw_P_vs_A=log2fc,
  log2FC_shrunken_P_vs_A=lfc_shrunken,
  DESeq2_pvalue=pvalue,
  DESeq2_padj=padj,
  Significance=stars,
  Data_source=source_type,
  stringsAsFactors=FALSE
)
save_tsv(sample_df[, c("Sample", "Condition", "Group", "Raw_count", "Normalized_count")],
         file.path(OUTDIR, paste0(GENE, "_sample_expression.tsv")))
save_tsv(group_df[, c("Group", "N", "Mean", "SD", "SEM", "Median", "Min", "Max")],
         file.path(OUTDIR, paste0(GENE, "_group_summary.tsv")))
save_tsv(stat_df,
         file.path(OUTDIR, paste0(GENE, "_DESeq2_statistics.tsv")))

message("[3/5] Drawing publication-ready mean+SEM+dot plot...")
upper_data <- max(c(sample_df$Normalized_count,
                    group_df$Mean + group_df$SEM), na.rm=TRUE)
if (!is.finite(upper_data) || upper_data <= 0) upper_data <- 1
bracket <- upper_data * 1.11
bracket_tick <- upper_data * 0.028
text_y <- upper_data * 1.23
axis_top <- upper_data * 1.40

palette <- c("Annual"="#DF985C", "Perennial"="#4D86B9")
fig <- ggplot() +
  geom_col(data=group_df,
           aes(x=X, y=Mean, fill=Group),
           width=0.62, alpha=0.82, color="black", linewidth=0.3) +
  geom_errorbar(data=group_df,
                aes(x=X, ymin=pmax(Mean-SEM, 0), ymax=Mean+SEM),
                width=0.16, linewidth=0.63, color="black") +
  geom_point(data=sample_df,
             aes(x=X_jitter, y=Normalized_count, color=Group),
             shape=21, fill="white", stroke=1.0, size=2.8, alpha=0.98) +
  annotate("segment", x=1, xend=1, y=bracket-bracket_tick, yend=bracket, linewidth=0.5) +
  annotate("segment", x=1, xend=2, y=bracket, yend=bracket, linewidth=0.5) +
  annotate("segment", x=2, xend=2, y=bracket-bracket_tick, yend=bracket, linewidth=0.5) +
  annotate("text", x=1.5, y=text_y, label=sig_label, size=4.0, fontface="bold") +
  scale_fill_manual(values=palette, guide="none") +
  scale_color_manual(values=palette, guide="none") +
  scale_x_continuous(breaks=c(1,2), labels=c("Annual", "Perennial"),
                     limits=c(0.55,2.45), expand=c(0,0)) +
  scale_y_continuous(expand=expansion(mult=c(0,0))) +
  coord_cartesian(ylim=c(0,axis_top), clip="off") +
  labs(title=GENE,
       x=NULL,
       y="Normalized read counts (DESeq2 size factors)",
       caption="Bars = mean; error bars = SEM; points = biological replicates.\nSignificance: DESeq2 Wald test, BH-adjusted p-value (P vs A).") +
  theme_classic(base_size=12) +
  theme(plot.title=element_text(hjust=0.5, face="plain", size=15),
        axis.title.y=element_text(size=11),
        axis.text.x=element_text(size=12, color="black"),
        axis.text.y=element_text(size=10, color="black"),
        axis.line=element_line(linewidth=0.5),
        plot.caption=element_text(hjust=0, size=8.2, color="#555555",
                                  margin=margin(t=12)),
        plot.margin=margin(t=13,r=16,b=10,l=10))

if (Sys.getenv("LABEL_A05", "0") == "1" && "A05" %in% sample_df$Sample) {
  fig <- fig + geom_text(data=subset(sample_df, Sample=="A05"),
    aes(x=X_jitter, y=Normalized_count, label=Sample),
    vjust=-0.85, size=3, color="black")
}

png_file <- file.path(OUTDIR, paste0(GENE, "_Annual_vs_Perennial_bar_dot.png"))
pdf_file <- file.path(OUTDIR, paste0(GENE, "_Annual_vs_Perennial_bar_dot.pdf"))
ggsave(png_file, plot=fig, width=5.6, height=5.6, dpi=600, bg="white")
ggsave(pdf_file, plot=fig, width=5.6, height=5.6,
       device=grDevices::pdf, useDingbats=FALSE, bg="white")

message("[4/5] Optional A05 sensitivity analysis...")
if (Sys.getenv("RUN_A05_SENSITIVITY", "0") == "1") {
  samples20 <- setdiff(samples, "A05")
  # Use original counts, not values adjusted for outliers in the prior fit.
  md <- as.data.frame(colData(dds))[samples20, , drop=FALSE]
  md$condition <- factor(as.character(md$condition), levels=c("A", "P"))
  dds20 <- DESeqDataSetFromMatrix(
    countData=counts(dds, normalized=FALSE)[, samples20, drop=FALSE],
    colData=md, design=~condition
  )
  dds20 <- DESeq(dds20)
  res20 <- results(dds20, contrast=c("condition", "P", "A"), alpha=0.05)
  gene20 <- res20[GENE, ]
  sens <- data.frame(
    Analysis=c("All_21", "Without_A05_20"),
    Annual_n=c(11,10), Perennial_n=c(10,10),
    log2FC_P_vs_A=c(log2fc, as.numeric(gene20$log2FoldChange)),
    pvalue=c(pvalue, as.numeric(gene20$pvalue)),
    padj=c(padj, as.numeric(gene20$padj)),
    stringsAsFactors=FALSE
  )
  save_tsv(sens, file.path(OUTDIR, paste0(GENE, "_A05_sensitivity.tsv")))
  message("Sensitivity report written: ", GENE, "_A05_sensitivity.tsv")
}

writeLines(c(
  paste("Gene:",GENE), paste("Data source:",source_type),
  "Group convention: A = Annual, P = Perennial",
  "Values on bars and dots: DESeq2 size-factor normalized ORIGINAL counts",
  "Error bars: biological-replicate standard error (SEM)",
  "Significance: DESeq2 model fit across all filtered genes, Wald p, BH padj",
  "Do not use t-tests on normalized counts to replace the DESeq2 p-value.",
  "If Cook's outlier replacement occurred, the fitted p-value may use replacement counts,",
  "while plotted original normalized counts still show the actual observed samples.",
  "If padj = NA, no statistical significance should be claimed.",
  paste("Finished:", as.character(Sys.time()))
), file.path(OUTDIR, "plot_methods.txt"))

message("[5/5] Complete: ", OUTDIR)
print(stat_df)
print(group_df)
