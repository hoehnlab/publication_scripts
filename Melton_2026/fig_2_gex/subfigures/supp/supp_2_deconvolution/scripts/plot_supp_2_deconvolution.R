#!/usr/bin/env Rscript
# Supplementary Figure 2: whole-tissue cell-type deconvolution.
#
# Same per-spot cell2location pie rendering as Figure 2's deconvolution panel
# (fig2d / make_pies), but ZOOMED OUT to the entire tissue instead of cropped to
# a few GC polygons. One whole-tissue pie map per example section (tonsil_12 and
# thymus_slice1), sharing the Figure-2 cell-type legend (Myeloid/APC + stromal
# folded into "Other"; cTEC/mTEC kept).
suppressPackageStartupMessages({
  library(dplyr); library(data.table); library(ggplot2); library(cowplot)
  library(Seurat); library(SeuratObject); library(scatterpie)
})
fig2_paths <- Sys.getenv("FIG2_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R"))
if (!file.exists(fig2_paths)) fig2_paths <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R")
source(fig2_paths)

out_dir <- file.path(fig2_dir, "subfigures", "supp", "supp_2_deconvolution", "analysis")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Cell-type folding + palette -- identical scheme to Figure 2's pies.
ct_order_c <- c(setdiff(celltype_order, c("Myeloid/APC", "Other stromal/vascular")), "Other")
pal_c <- c(celltype_palette[setdiff(ct_order_c, "Other")], Other = "#737373")

# Example sections (tonsil_12, thymus_slice1) from the manifest flag, same as fig2.
example <- gex_sample_manifest %>% filter(is_example)
spec_tonsil <- example[example$tissue == "Tonsil", ][1, ]
spec_thymus <- example[example$tissue == "Thymus", ][1, ]

# Whole-tissue per-spot pies over the H&E (no GC crop; pad_frac trims the empty
# border around the tissue spots).
make_pies_whole <- function(spec, pad_frac = 0.02) {
  proportions_path <- file.path(cell2location_dir, "results", spec$sample, "cell2location_proportions.csv")
  if (!file.exists(proportions_path)) { message("  MISSING pies: ", proportions_path); return(ggplot() + theme_void()) }
  proportions <- fread(proportions_path, check.names = FALSE) %>% as.data.frame()
  obj <- readRDS(spec$object_path)
  image_name <- SeuratObject::Images(obj)[[1]]
  coords <- SeuratObject::GetTissueCoordinates(obj, image = image_name, scale = spec$image_scale) %>% as.data.frame()
  coords$barcode <- rownames(coords)
  xc <- intersect(c("x", "imagecol", "col"), colnames(coords))[[1]]
  yc <- intersect(c("y", "imagerow", "row"), colnames(coords))[[1]]
  coords <- coords[, c("barcode", xc, yc)]; colnames(coords) <- c("barcode", "x", "y")
  pie_data <- inner_join(coords, proportions, by = "barcode")

  fold <- intersect(c("Myeloid/APC", "Other stromal/vascular"), colnames(pie_data))
  keep <- intersect(setdiff(ct_order_c, "Other"), colnames(pie_data))
  pie_data$Other <- pmax(0, rowSums(pie_data[, fold, drop = FALSE], na.rm = TRUE))
  pie_columns <- c(keep, "Other")

  # whole-tissue extent = range over ALL spots, padded by pad_frac
  pad <- pad_frac * max(diff(range(pie_data$x)), diff(range(pie_data$y)))
  xr <- range(pie_data$x) + c(-pad, pad); yr <- range(pie_data$y) + c(-pad, pad)
  # radius ~ spot pitch so pies nearly touch, matching fig2d
  cc <- as.matrix(pie_data[, c("x", "y")])
  pitch <- if (nrow(cc) > 1) { D <- as.matrix(dist(cc)); diag(D) <- Inf; stats::median(apply(D, 1, min)) } else diff(xr) * 0.05
  pie_radius <- 0.5 * pitch
  tissue_raster <- grDevices::as.raster(SeuratObject::GetImage(obj, mode = "raster", image = image_name))
  ggplot(pie_data, aes(x = x, y = y)) +
    annotation_raster(tissue_raster, xmin = 0, xmax = ncol(tissue_raster), ymin = 0, ymax = nrow(tissue_raster), interpolate = FALSE) +
    scatterpie::geom_scatterpie(aes(x = x, y = y, r = pie_radius), cols = pie_columns, color = NA, alpha = 0.95) +
    scale_fill_manual(values = pal_c, breaks = ct_order_c, name = "Cell type") +
    scale_y_reverse(limits = c(yr[2], yr[1]), expand = c(0, 0)) +
    scale_x_continuous(limits = xr, expand = c(0, 0)) +
    coord_fixed() + labs(title = spec$tissue, x = NULL, y = NULL) +
    theme_void(base_size = 8) +
    theme(plot.title = element_text(hjust = 0.5, size = 8, colour = "black"),
          legend.position = "none", plot.margin = margin(2, 2, 2, 2))
}

message("Rendering whole-tissue pies: ", spec_tonsil$sample, " + ", spec_thymus$sample)
p_tonsil <- make_pies_whole(spec_tonsil)
p_thymus <- make_pies_whole(spec_thymus)

# Shared cell-type legend (same as Figure 2).
cell_legend_src <- ggplot(data.frame(ct = factor(ct_order_c, levels = ct_order_c), y = 1),
                          aes(x = ct, y = y, fill = ct)) +
  geom_col() +
  scale_fill_manual(values = pal_c, breaks = ct_order_c, name = "Cell type") +
  theme(legend.position = "right",
        legend.text = element_text(colour = "black", size = 6),
        legend.title = element_text(colour = "black", size = 7),
        legend.key.size = grid::unit(0.12, "in"))
cell_legend <- cowplot::get_legend(cell_legend_src)

fig <- plot_grid(p_tonsil, p_thymus, cell_legend, ncol = 3, rel_widths = c(1, 1, 0.45),
                 labels = c("a", "b", ""), label_size = 9, label_fontface = "bold")
ggsave(file.path(out_dir, "supp_2_deconvolution.pdf"), fig, width = 10, height = 5, device = grDevices::cairo_pdf)
ggsave(file.path(out_dir, "supp_2_deconvolution.png"), fig, width = 10, height = 5, dpi = 300, bg = "white")
cat("wrote supp_2_deconvolution.{pdf,png} to", out_dir, "\n")
