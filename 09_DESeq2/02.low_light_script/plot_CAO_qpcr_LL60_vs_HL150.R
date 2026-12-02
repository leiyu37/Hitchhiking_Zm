#!/usr/bin/env Rscript
# CAO (Zmar_015735) RT-qPCR: mean +/- SEM, biological replicates,
# Welch tests on delta Ct, Holm correction across three contrasts.
# Display LL60 and HL150 only; retain all 32 samples for original statistics.
suppressPackageStartupMessages({
    library(readxl)
    library(ggplot2)
})

# 1. Paths and parameters -------------------------------------------------
WORK <- path.expand("~/03_SouthKorea_article/lowlight/10_qpcr")
INPUT <- file.path(WORK, "CAO_qpcr_results.xlsx")
OUTDIR <- file.path(WORK, "CAO_expression", "LL60_vs_HL150")
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
stopifnot(file.exists(INPUT))
groups <- c("LL25", "LL60", "HL150")
colors <- c(LL25 = "#619CFF", LL60 = "#00BA38", HL150 = "#F8766D")
expected <- c(paste0("25-", 1:10), paste0("60-", 1:10), paste0("150-", 1:12))

# 2. Read original workbook; match target and reference by sample ID -------
# Sheet1: two header rows; A:C = PP2A1; E:G = CAO; D = blank separator.
x <- read_excel(INPUT, sheet = "Sheet1", skip = 2, col_names = FALSE,
                col_types = c("text", "numeric", "numeric", "skip",
                              "text", "numeric", "numeric"),
                .name_repair = "unique")
if (ncol(x) != 6L) stop("Unexpected Excel column layout.")
ref <- data.frame(Sample = trimws(x[[1]]), Ct_PP2A1 = x[[2]], SD_PP2A1 = x[[3]])
target <- data.frame(Sample = trimws(x[[4]]), Ct_CAO = x[[5]], SD_CAO = x[[6]])
ref <- ref[!is.na(ref$Sample) & nzchar(ref$Sample), , drop = FALSE]
target <- target[!is.na(target$Sample) & nzchar(target$Sample), , drop = FALSE]
for (z in list(ref, target)) {
    if (anyDuplicated(z$Sample) || !setequal(z$Sample, expected))
        stop("Missing, duplicated or unexpected sample IDs in PP2A1 or CAO.")
}
dat <- merge(ref, target, by = "Sample", sort = FALSE)
dat <- dat[match(expected, dat$Sample), , drop = FALSE]
if (any(!is.finite(dat$Ct_PP2A1)) || any(!is.finite(dat$Ct_CAO)) ||
    any(dat$Ct_PP2A1 <= 0) || any(dat$Ct_CAO <= 0))
    stop("Missing or invalid Ct values.")
dat$Group <- factor(sub("-.*$", "", dat$Sample),
                    levels = c("25", "60", "150"), labels = groups)
stopifnot(identical(as.integer(table(dat$Group)), c(10L, 10L, 12L)))

# 3. Relative expression -------------------------------------------------
# Assumes a stable reference gene and approximately equal 100% efficiencies.
dat$DeltaCt <- dat$Ct_CAO - dat$Ct_PP2A1
calibrator <- mean(dat$DeltaCt[dat$Group == "HL150"])
dat$DeltaDeltaCt <- dat$DeltaCt - calibrator
dat$Relative_expression <- 2^(-dat$DeltaDeltaCt)
# No additional arithmetic-mean scaling of the HL150 group.

summary_df <- do.call(rbind, lapply(groups, function(g) {
    d <- dat[dat$Group == g, , drop = FALSE]
    y <- d$Relative_expression
    data.frame(Group = g, N = length(y), Mean_DeltaCt = mean(d$DeltaCt),
               SD_DeltaCt = sd(d$DeltaCt), Mean = mean(y), SD = sd(y),
               SEM = sd(y)/sqrt(length(y)), Median = median(y),
               Min = min(y), Max = max(y),
               Geometric_mean = 2^(calibrator - mean(d$DeltaCt)))
}))
summary_df$X <- match(summary_df$Group, groups)
dat$X <- as.integer(dat$Group)

# 4. Statistics on delta Ct (not exponentiated expression) ----------------
welch <- oneway.test(DeltaCt ~ Group, data = dat, var.equal = FALSE)
kw <- kruskal.test(DeltaCt ~ Group, data = dat)
# Bracket order: adjacent groups first, outer groups last.
pairs <- list(c("LL25", "LL60"), c("LL60", "HL150"), c("LL25", "HL150"))
stat_df <- do.call(rbind, lapply(pairs, function(pair) {
    a <- dat$DeltaCt[dat$Group == pair[1]]
    b <- dat$DeltaCt[dat$Group == pair[2]]
    tt <- t.test(a, b, var.equal = FALSE, alternative = "two.sided")
    log2fc <- mean(b) - mean(a)
    data.frame(Contrast = paste(pair, collapse = "_vs_"),
               Group1 = pair[1], Group2 = pair[2],
               DeltaCt_difference = mean(a) - mean(b),
               log2FC = log2fc, Fold_change = 2^log2fc,
               FC_CI95_lower = 2^(-tt$conf.int[2]),
               FC_CI95_upper = 2^(-tt$conf.int[1]),
               t = unname(tt$statistic), df = unname(tt$parameter),
               pvalue = tt$p.value)
}))
stat_df$padj <- p.adjust(stat_df$pvalue, method = "holm")
# Use strict thresholds, including exact boundary values.
stat_df$Significance <- ifelse(stat_df$padj < 0.0001, "****",
    ifelse(stat_df$padj < 0.001, "***", ifelse(stat_df$padj < 0.01, "**",
    ifelse(stat_df$padj < 0.05, "*", "ns"))))

# 5. Plot LL60 and HL150 only; preserve original calibration and tests -----
plot_groups <- c("LL60", "HL150")
plot_dat <- dat[dat$Group %in% plot_groups, , drop = FALSE]
plot_dat$Group <- factor(as.character(plot_dat$Group), levels = plot_groups)
plot_dat$X <- as.integer(plot_dat$Group)
stopifnot(identical(as.integer(table(plot_dat$Group)), c(10L, 12L)))
plot_summary <- summary_df[match(plot_groups, summary_df$Group), , drop = FALSE]
plot_summary$X <- seq_along(plot_groups)
plot_stat <- stat_df[stat_df$Contrast == "LL60_vs_HL150", , drop = FALSE]
stopifnot(nrow(plot_stat) == 1L)
set.seed(20261126)
plot_dat$X_jitter <- plot_dat$X + runif(nrow(plot_dat), -0.19, 0.19)
upper <- max(plot_dat$Relative_expression, plot_summary$Mean + plot_summary$SEM)
plot_stat$x1 <- 1
plot_stat$x2 <- 2
plot_stat$y <- upper * 1.10
tick <- upper * 0.025
plot_stat$label_y <- plot_stat$y + upper * 0.032
axis_top <- upper * 1.26

fig <- ggplot() +
    geom_col(data = plot_summary, aes(x = X, y = Mean, fill = Group),
             width = 0.62, alpha = 0.82, colour = "black", linewidth = 0.35) +
    geom_errorbar(data = plot_summary,
                  aes(x = X, ymin = pmax(0, Mean - SEM), ymax = Mean + SEM),
                  width = 0.16, linewidth = 0.65, colour = "black") +
    geom_point(data = plot_dat, aes(x = X_jitter, y = Relative_expression, colour = Group),
               shape = 21, fill = "white", size = 3.0, stroke = 1.0) +
    geom_segment(data = plot_stat, aes(x = x1, xend = x2, y = y, yend = y),
                 linewidth = 0.5) +
    geom_segment(data = plot_stat, aes(x = x1, xend = x1, y = y - tick, yend = y),
                 linewidth = 0.5) +
    geom_segment(data = plot_stat, aes(x = x2, xend = x2, y = y - tick, yend = y),
                 linewidth = 0.5) +
    geom_text(data = plot_stat,
              aes(x = (x1 + x2)/2, y = label_y, label = Significance),
              size = 4.2) +
    scale_fill_manual(values = colors[plot_groups], guide = "none") +
    scale_colour_manual(values = colors[plot_groups], guide = "none") +
    scale_x_continuous(breaks = 1:2,
                       labels = paste0(plot_groups, "\n(n = ", plot_summary$N, ")"),
                       limits = c(0.5, 2.5), expand = c(0, 0)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0))) +
    coord_cartesian(ylim = c(0, axis_top)) +
    labs(title = expression("Zmar_015735 (" * italic(CAO) * ")"),
         x = "Light treatment",
         y = expression("Relative expression (" * 2^{-Delta * Delta * Ct} * ")")) +
    theme_classic(base_size = 13) +
    theme(plot.title = element_text(hjust = 0.5, size = 16),
          axis.title = element_text(size = 12),
          axis.text = element_text(colour = "black", size = 11),
          axis.line = element_line(linewidth = 0.55),
          plot.margin = margin(12, 15, 10, 10))

# 6. Export figures and statistical tables --------------------------------
prefix <- file.path(OUTDIR, "Zmar_015735_CAO_qpcr_LL60_vs_HL150")
ggsave(paste0(prefix, ".pdf"), fig, width = 5.6, height = 5.6,
       units = "in", device = grDevices::pdf, useDingbats = FALSE, bg = "white")
ggsave(paste0(prefix, ".png"), fig, width = 5.6, height = 5.6,
       units = "in", dpi = 600, bg = "white")
ggsave(paste0(prefix, ".tiff"), fig, width = 5.6, height = 5.6,
       units = "in", dpi = 600, compression = "lzw", bg = "white")
write_tsv <- function(z, file) write.table(z, file.path(OUTDIR, file),
    sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
write_tsv(plot_dat[, setdiff(names(plot_dat), c("X", "X_jitter"))], "CAO_sample_expression.tsv")
write_tsv(plot_summary[, setdiff(names(plot_summary), "X")], "CAO_group_summary.tsv")
write_tsv(plot_stat[, setdiff(names(plot_stat), c("x1", "x2", "y", "label_y"))],
          "CAO_LL60_vs_HL150_Welch_Holm.tsv")
# Keep original comparison family for reproducibility.
write_tsv(stat_df, "CAO_all3_pairwise_Welch_Holm.tsv")
write_tsv(data.frame(Test = c("Welch_ANOVA", "Kruskal_Wallis"),
    Statistic = c(unname(welch$statistic), unname(kw$statistic)),
    df1 = c(unname(welch$parameter[1]), unname(kw$parameter[1])),
    df2 = c(unname(welch$parameter[2]), NA_real_),
    pvalue = c(welch$p.value, kw$p.value)), "CAO_overall_tests.tsv")
writeLines(c(paste("HL150 mean delta Ct:", calibrator),
    "Relative expression = 2^(-delta delta Ct); no further scaling.",
    "Bars = arithmetic mean; error bars = biological-replicate SEM.",
    "Pairwise two-sided Welch t-tests on delta Ct; Holm across 3 comparisons.",
    "Fold-change confidence intervals are unadjusted 95% intervals.",
    "All 32 samples retained for statistical comparisons; only LL60 and HL150 (22 samples) plotted.",
    "Independence, reference stability and efficiencies assumed."),
    file.path(OUTDIR, "plot_methods.txt"))
capture.output(sessionInfo(), file = file.path(OUTDIR, "sessionInfo.txt"))
print(plot_summary)
print(plot_stat[, c("Contrast", "Fold_change", "pvalue", "padj", "Significance")])
print(welch)
cat("Done. Output:", OUTDIR, "\n")
