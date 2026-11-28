#!/usr/bin/env Rscript

# Global Moran's I per WHOLE tissue section (not per GC polygon). For each
# section in the two multi-sample SIRUP objects (thymus + tonsil), compute a
# global Moran's I for each key marker gene over ALL spots in the section, then
# compare Thymus vs Tonsil. Uses the normalized Spatial "data" layer (NOT ALRA
# -- imputation would inflate spatial autocorrelation) and k=6 nearest-neighbour,
# row-standardized weights (k=6 = the Visium hex neighbourhood over the full
# section).
#
# Load the two pooled SIRUP objects and call spatialMoran ONCE PER GENE on each
# whole object. spatialMoran builds its own per-section neighbour graph and
# returns a `$summary` data.frame with one row per section
# (image = "<sample>::<image>"). image_scale / swap_coords come from object
# metadata, so they are NOT passed.

suppressPackageStartupMessages({
  library(dplyr); library(data.table); library(ggplot2)
  library(Seurat); library(SeuratObject)
})

fig2_paths <- Sys.getenv("FIG2_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R"))
if (!file.exists(fig2_paths)) fig2_paths <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R")
source(fig2_paths)
load_sirup()

tissue_colors <- c(Thymus = "#7B3294", Tonsil = "#008837")
out_dir <- fig2_analysis_dir("supp_04_spatial_autocorrelation")
moran_assay <- "Spatial"

rows <- list()
for (grp in c("thymus", "tonsil")) {
  message("=== ", grp, " object ===")
  obj <- load_fig2_object(grp)
  # Set DefaultAssay to "Spatial" so the layer="data" fetch reads the normalized
  # Spatial assay (not ALRA).
  obj <- updateSpatial(obj, function(s) { SeuratObject::DefaultAssay(s) <- moran_assay; s })
  samples <- spatialSamples(obj)
  # n_spots = all spots per section (ncol per section).
  nsp_by_sample <- vapply(samples, function(s) as.integer(ncol(getSpatial(obj, s))), integer(1))
  obj_genes <- unique(unlist(lapply(samples, function(s) rownames(getSpatial(obj, s)))))
  present <- intersect(key_marker_genes, obj_genes)
  for (g in present) {
    res <- tryCatch(
      spatialMoran(obj, variable = g, variable_type = "feature", layer = "data", k = 6),
      error = function(e) { message("  Moran failed ", grp, " ", g, ": ", conditionMessage(e)); NULL })
    if (is.null(res)) next
    # res$summary: one row per section; image column is "<sample>::<image>".
    for (j in seq_len(nrow(res$summary))) {
      srow <- res$summary[j, ]
      samp <- strsplit(as.character(srow$image), "::", fixed = TRUE)[[1L]][[1L]]
      mrow <- gex_sample_manifest[gex_sample_manifest$sample == samp, ]
      rows[[paste(samp, g, sep = "_")]] <- data.frame(
        sample = samp, tissue = mrow$tissue[[1L]], label = mrow$label[[1L]], gene = g,
        moran_i = srow$moran_i, p_value = srow$p_value,
        n_spots = unname(nsp_by_sample[[samp]]), k = res$k, row.names = NULL)
    }
  }
  rm(obj); gc()
}
dt <- rbindlist(rows)
dt$gene <- factor(dt$gene, levels = key_marker_genes)
dt$tissue <- factor(dt$tissue, levels = c("Thymus", "Tonsil"))
fwrite(dt, file.path(out_dir, "section_moran.csv"))

cat("\n=== per-section global Moran's I (all spots) ===\n")
print(dt[, .(sample, gene, moran_i = round(moran_i, 3), n_spots)])

cat("\n=== Thymus vs Tonsil per gene (mean Moran's I; Wilcoxon p) ===\n")
summ <- dt[, .(mean_thy = mean(moran_i[tissue == "Thymus"]),
               mean_ton = mean(moran_i[tissue == "Tonsil"]),
               p = tryCatch(wilcox.test(moran_i ~ tissue)$p.value, error = function(e) NA_real_)),
           by = gene]
print(summ)

# boxplot per gene, Thymus vs Tonsil (points = sections)
p <- ggplot(dt, aes(tissue, moran_i, fill = tissue)) +
  geom_boxplot(width = 0.6, outlier.shape = NA, linewidth = 0.4, alpha = 0.85) +
  geom_jitter(width = 0.12, size = 0.8, alpha = 0.8) +
  facet_wrap(~ gene, nrow = 1) +
  scale_fill_manual(values = tissue_colors, guide = "none") +
  labs(x = NULL, y = "Global Moran's I (per section)",
       title = "Whole-section spatial autocorrelation (points = sections)") +
  theme_bw(base_size = 9) +
  theme(plot.title = element_text(hjust = 0.5, size = 9), panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(file.path(out_dir, "section_moran_by_tissue.pdf"), p, width = 9, height = 3, device = grDevices::cairo_pdf)
ggsave(file.path(out_dir, "section_moran_by_tissue.png"), p, width = 9, height = 3, dpi = 300, bg = "white")
cat("\nWrote section_moran.csv + section_moran_by_tissue.{pdf,png} to", out_dir, "\n")
