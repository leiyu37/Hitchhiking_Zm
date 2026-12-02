
pak::pak("omixcore/LDblockR")
library(LDblockR)
packageVersion("LDblockR")  # 0.0.1

x_plink <- read_plink(file.path("/Users/lyu/Zm/KoreaZm_final/56_LDblock_kbjb/", "mydata"),
                      min_maf = 0, max_missing = 1, quiet = TRUE)

ld <- ld_compute(x_plink, measure = "r2", r2_method = "dosage")
blocks <- read.table(regional[["fixed_blocks"]], header = TRUE,
                     sep = "\t", stringsAsFactors = FALSE)
special <- read.table(regional[["special"]], header = TRUE,
                      sep = "\t", stringsAsFactors = FALSE)

p <- plot_ld(ld, genes = "/Users/lyu/Downloads/Zostera_marina.gff3", metric = "r2")

save_ld_plot(p, "regional_LD.png", genes = "/Users/lyu/Downloads/Zostera_marina.gff3", width = 100, height = 100, dpi = 300)


library(LDblockR)
#packageVersion("LDblockR")  # 0.0.1

x_plink <- read_plink(file.path("/Users/lyu/Zm/KoreaZm_final/56_LDblock_kbjb_good/", "mydata"), min_maf = 0, max_missing = 1)

ld <- ld_compute(x_plink, measure = "r2", r2_method = "dosage")

p <- plot_ld(ld, metric = "r2", heatmap_colors = c("#FFFDF2", "#FDBB55", "#B40426"), show_snp_connectors = FALSE, show_snp_labels = FALSE)
save_ld_plot(p, "regional_LD.pdf", width = 5, height = 4)
