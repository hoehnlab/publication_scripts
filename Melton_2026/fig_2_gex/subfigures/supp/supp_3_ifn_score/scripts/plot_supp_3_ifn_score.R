#!/usr/bin/env Rscript
# Supplementary Figure 3: GC polygons in tonsil_12 and thymus_slice1 highlighted by
# their Hallmark type-I IFN score, beside a boxplot of the per-GC IFN score across
# all thymus eGCs vs all tonsil GCs.
#
# Score: UCell on the MSigDB hallmark IFN-alpha set, computed per spot and averaged
# within each annotated GC polygon. SIRUP is used throughout -- load_fig2_object,
# getSpatial, fig2_region_labels, setAnalysis, and plotSpatialPolygons (which fills
# each polygon by the stored per-GC score).
suppressPackageStartupMessages({
  library(dplyr); library(data.table); library(ggplot2); library(cowplot)
  library(Seurat); library(SeuratObject); library(UCell)
})
fig2_paths <- Sys.getenv("FIG2_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R"))
if (!file.exists(fig2_paths)) fig2_paths <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R")
source(fig2_paths); load_sirup()

tissue_colors <- c(Thymus = "#7B3294", Tonsil = "#008837")
ifn_fill <- c("grey92", "#B2182B")   # low -> high IFN score
out_dir <- file.path(fig2_dir, "subfigures", "supp", "supp_3_ifn_score", "analysis")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# p-value formatter (matches Figure 3 / supp 1).
p_lab <- function(p) vapply(p, function(x) {
  if (is.na(x)) return("P=NA"); if (x < 1e-16) return("P<1e-16")
  paste0("P=", format(signif(x, 3), trim = TRUE, drop0trailing = TRUE)) }, character(1))

# Per-spot UCell Hallmark IFN score on one section's Seurat.
score_section <- function(seu) {
  DefaultAssay(seu) <- "Spatial"
  genes <- intersect(hallmark_ifna, rownames(seu))
  UCell::AddModuleScore_UCell(seu, features = list(IFN = genes), name = "_UCell", assay = "Spatial")
}

objs <- list(thymus = load_fig2_object("thymus"), tonsil = load_fig2_object("tonsil"))
per_gc <- list()
for (grp in names(objs)) {
  obj <- objs[[grp]]
  gc_rows <- list()
  for (s in spatialSamples(obj)) {
    seu <- score_section(getSpatial(obj, s))
    m <- seu[[]]
    lab <- fig2_region_labels(m)
    gc <- !is.na(lab) & lab == "gc"
    if (!any(gc)) next
    d <- data.frame(sample = s, polygon_id = as.character(m$polygon_id[gc]),
                    score = m$IFN_UCell[gc], stringsAsFactors = FALSE)
    gc_rows[[s]] <- d %>% group_by(sample, polygon_id) %>%
      summarise(ifn_score = mean(score), n_spots = dplyr::n(), .groups = "drop")
  }
  gc_df <- bind_rows(gc_rows)
  gc_df$tissue <- if (grp == "thymus") "Thymus" else "Tonsil"
  per_gc[[grp]] <- gc_df
  # Store per-GC score as a polygon analysis so plotSpatialPolygons can fill by it.
  objs[[grp]] <- setAnalysis(objs[[grp]], "gc_ifn",
                             as.data.frame(gc_df[, c("polygon_id", "ifn_score")]))
}
per_gc_all <- bind_rows(per_gc)
per_gc_all$tissue <- factor(per_gc_all$tissue, levels = c("Thymus", "Tonsil"))
fwrite(per_gc_all, file.path(out_dir, "per_gc_hallmark_ifn_score.csv"))
fill_lim <- range(per_gc_all$ifn_score, na.rm = TRUE)

# ---- spatial polygon maps (tonsil_12, thymus_slice1), filled by per-GC IFN score,
# sharing one color scale ----
make_spatial <- function(grp, s, title, show_legend = TRUE) {
  gc_ids <- per_gc[[grp]]$polygon_id[per_gc[[grp]]$sample == s]
  plotSpatialPolygons(objs[[grp]], images = s, polygon_val = gc_ids,
                      fill_analysis = "gc_ifn", fill_column = "ifn_score",
                      analysis_fill = ifn_fill, polygon_alpha = 0.8, polygon_color = "white",
                      label = FALSE) +
    scale_fill_viridis_c(limits = fill_lim, name = "Type-I IFN\nscore",
                         guide = if (show_legend) "colourbar" else "none") +
    labs(title = title) +
    theme(plot.title = element_text(colour = "black", hjust = 0.5, size = 8),
          legend.title = element_text(colour = "black", size = 7), legend.text = element_text(colour = "black", size = 6),
          legend.key.height = grid::unit(0.18, "in"), legend.key.width = grid::unit(0.1, "in"))
}
sp_tonsil <- make_spatial("tonsil", "tonsil_12", "Tonsil", show_legend = FALSE)
sp_thymus <- make_spatial("thymus", "thymus_slice1", "Thymus", show_legend = TRUE)

# ---- boxplot: per-GC IFN score, all thymus eGCs vs all tonsil GCs ----
pval <- tryCatch(wilcox.test(ifn_score ~ tissue, data = per_gc_all)$p.value, error = function(e) NA_real_)
bracket <- data.frame(group1 = "Thymus", group2 = "Tonsil",
                      y.position = max(per_gc_all$ifn_score, na.rm = TRUE) * 1.05,
                      p.label = p_lab(pval))
box <- ggplot(per_gc_all, aes(tissue, ifn_score, fill = tissue)) +
  geom_boxplot(width = 0.6, outlier.shape = NA, linewidth = 0.4, alpha = 0.85) +
  geom_jitter(width = 0.12, size = 0.5, alpha = 0.6) +
  ggpubr::stat_pvalue_manual(bracket, label = "p.label", tip.length = 0.01, size = 2, bracket.size = 0.3) +
  scale_fill_manual(values = tissue_colors, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  labs(x = NULL, y = NULL, title = "Type-I IFN score") +
  theme_bw(base_size = 8) +
  theme(text = element_text(colour = "black"),
        plot.title = element_text(colour = "black", hjust = 0.5, size = 8),
        axis.title = element_text(colour = "black", size = 7),
        axis.text = element_text(colour = "black", size = 7),
        panel.grid.minor = element_blank(), legend.position = "none")

# ---- compose: tonsil | thymus spatial maps side by side + smaller boxplot ----
fig <- plot_grid(sp_tonsil, sp_thymus, box, ncol = 3, rel_widths = c(1.2, 1.45, 0.8),
                 labels = c("a", "b", "c"), label_size = 9, label_fontface = "bold")
ggsave(file.path(out_dir, "supp_3_ifn_score.pdf"), fig, width = 11, height = 4, device = grDevices::cairo_pdf)
ggsave(file.path(out_dir, "supp_3_ifn_score.png"), fig, width = 11, height = 4, dpi = 300, bg = "white")
cat("Wilcoxon P (thymus vs tonsil per-GC IFN):", signif(pval, 3), "\n")
cat("n GCs -- thymus:", sum(per_gc_all$tissue == "Thymus"), " tonsil:", sum(per_gc_all$tissue == "Tonsil"), "\n")
cat("wrote supp_3_ifn_score.{pdf,png} to", out_dir, "\n")
