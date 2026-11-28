#!/usr/bin/env Rscript
# Supplementary Figure 1: whole-section global Moran's I spatial autocorrelation of
# the marker genes (MS4A1, AICDA, CD3E, CD4, PDCD1), thymus vs tonsil, with a
# per-gene Wilcoxon rank-sum test. Reads the section_moran.csv produced by
# supp_04_spatial_autocorrelation; this script only makes the plot.
suppressPackageStartupMessages({ library(dplyr); library(data.table); library(ggplot2) })
fig2_paths <- Sys.getenv("FIG2_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R"))
if (!file.exists(fig2_paths)) fig2_paths <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R")
source(fig2_paths)

tissue_colors <- c(Thymus = "#7B3294", Tonsil = "#008837")
in_csv  <- file.path(fig2_analysis_dir("supp_04_spatial_autocorrelation"), "section_moran.csv")
out_dir <- file.path(fig2_dir, "subfigures", "supp", "supp_1_morans_I", "analysis")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

dt <- fread(in_csv)
dt$gene <- factor(dt$gene, levels = key_marker_genes)
dt$tissue <- factor(dt$tissue, levels = c("Thymus", "Tonsil"))

# p-value formatter matching Figure 3.
p_lab <- function(p) {
  vapply(p, function(x) {
    if (is.na(x)) return("P=NA")
    if (x < 1e-16) return("P<1e-16")
    paste0("P=", format(signif(x, 3), trim = TRUE, drop0trailing = TRUE))
  }, character(1))
}

# Per-gene Wilcoxon rank-sum test (thymus vs tonsil), drawn as a comparison
# bracket in the same style as the Figure 3 group comparisons.
stats <- as.data.frame(dt[, .(
  p = tryCatch(wilcox.test(moran_i ~ tissue)$p.value, error = function(e) NA_real_),
  ymax = max(moran_i, na.rm = TRUE)), by = gene])
stats$p_adj <- p.adjust(stats$p, method = "BH")   # BH correction across the 5 marker-gene tests
stats$group1 <- "Thymus"; stats$group2 <- "Tonsil"
stats$y.position <- stats$ymax * 1.08 + 0.02
stats$p.label <- p_lab(stats$p_adj)
cat("=== per-gene Wilcoxon (thymus vs tonsil), raw + BH-adjusted ===\n"); print(stats[, c("gene", "p", "p_adj", "p.label")])

p <- ggplot(dt, aes(tissue, moran_i, fill = tissue)) +
  geom_boxplot(width = 0.6, outlier.shape = NA, linewidth = 0.4, alpha = 0.85) +
  geom_jitter(width = 0.12, size = 0.8, alpha = 0.8) +
  ggpubr::stat_pvalue_manual(stats, label = "p.label", tip.length = 0.01, size = 2, bracket.size = 0.3) +
  facet_wrap(~ gene, nrow = 1) +
  scale_fill_manual(values = tissue_colors, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) +
  labs(x = NULL, y = "Moran's I", title = "Spatial autocorrelation") +
  theme_bw(base_size = 8) +
  theme(text = element_text(colour = "black"),
        plot.title = element_text(colour = "black", hjust = 0.5, size = 8),
        axis.title = element_text(colour = "black", size = 7),
        axis.text = element_text(colour = "black", size = 7),
        axis.text.x = element_text(colour = "black", size = 7, angle = 30, hjust = 1),
        strip.text = element_text(colour = "black", size = 8),
        panel.grid.minor = element_blank(), legend.position = "none")
ggsave(file.path(out_dir, "supp_1_morans_I.pdf"), p, width = 9, height = 3, device = grDevices::cairo_pdf)
ggsave(file.path(out_dir, "supp_1_morans_I.png"), p, width = 9, height = 3, dpi = 300, bg = "white")
cat("\nWrote supp_1_morans_I.{pdf,png} to", out_dir, "\n")
