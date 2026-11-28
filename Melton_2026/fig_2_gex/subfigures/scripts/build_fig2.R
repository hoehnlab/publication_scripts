#!/usr/bin/env Rscript

# Build the Figure 2 composite (spatial GEX). Story: ectopic MG-thymic GCs are
# SIMILAR (not identical) to tonsil GCs, with a few real differences.
#
# FULLY SELF-CONTAINED: EVERY panel is built LIVE as a ggplot object under the
# shared theme (no rasterization of pre-rendered PDFs). This keeps all TEXT
# vector at the correct absolute pt sizes; only the tissue background IMAGE is a
# raster layer inside a live ggplot.
#   row 1: a  GEX marker maps (MS4A1/AICDA/CD3E across tonsil + thymus), vertical tissue side-labels
#   row 2: b  annotated GC polygons | c  GC pseudobulk cross-correlation (Pearson r)
#   row 3: d  GC cell-type proportion pies | shared cell-type legend | e  GC cell-type composition bar
#   row 4: f  DEG volcano (thymic eGC vs tonsil GC) | g  curated Reactome GSEA
# The shared cell-type legend sits between panels d and e; the type-I IFN gene-set
# key is drawn inside panel f.
#
# Example spatial slices come from the manifest is_example flag (currently
# Thymus 1 = thymus_slice1 + Tonsil 12 = tonsil_12). Tonsil first, Thymus second.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(data.table)
  library(cowplot)
  library(patchwork)
  library(ggpubr)
  library(scales)
  library(Seurat)
  library(SeuratObject)
  library(scatterpie)
})

fig2_paths <- Sys.getenv("FIG2_GEX_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_gex_paths.R"))
if (!file.exists(fig2_paths)) {
  fig2_paths <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_gex_paths.R")
}
source(fig2_paths)

if (identical(Sys.getenv("SIRUP_INSTALLED"), "1")) {
  library(SIRUP)
} else {
  devtools::load_all(sirup_path, quiet = TRUE)
}

# Analysis-output dirs read by each panel. Panels a/b/e read the per-section
# Seurats (the multi-sample objects wrap them) + the GC polygon CSVs; the data
# panels (b pies, c, d, f, g) read the summary CSVs.
fig2_dir <- file.path(repo_dir, "fig_2_gex")
.ms <- function(step) { p <- file.path(fig2_dir, step, "analysis"); dir.create(p, recursive = TRUE, showWarnings = FALSE); p }
pseudobulk_dir        <- .ms("03_pseudobulk_deg_gsea")
polygon_summaries_dir <- .ms("04_polygon_summaries")
cell2location_dir     <- file.path(.ms("02_deconvolution"), "cell2location_analysis")
fig2_gex_dir          <- fig2_dir   # panel d reads file.path(fig2_gex_dir, "05_gc_crosscorrelation/analysis")
subfigure_dir         <- file.path(fig2_dir, "subfigures")
dir.create(subfigure_dir, recursive = TRUE, showWarnings = FALSE)
message("MULTISAMPLE figure: reading analysis outputs from ", fig2_dir)

# ---- shared style -------------------------------------------------------
tissue_colors <- c(Thymus = "#7B3294", Tonsil = "#008837")   # purple / green
tissue_labels <- c(Thymus = "Thymus", Tonsil = "Tonsil")
feature_colors <- c("white", "#B2182B")                      # GEX gradient (a)
set_colors <- c("Type-I IFN" = "#E6550D")
LS <- 9  # panel-label size (pt)

# hallmark_ifna (MSigDB HALLMARK_INTERFERON_ALPHA_RESPONSE, the panel-f highlight)
# is defined in fig2_gex_paths.R.

# Example slices are taken from the manifest is_example flag so this tracks any
# manifest change (Thymus 2 -> Thymus 1 etc.) without a hardcode.
example <- gex_sample_manifest %>% filter(is_example)
spec_tonsil <- example[example$tissue == "Tonsil", ][1, ]
spec_thymus <- example[example$tissue == "Thymus", ][1, ]

theme_set(theme_bw(base_size = 8))
# All text/labels black (theme_bw uses grey for axis text by default). Sizes
# follow the Figure 3 rules: titles/strips 8, axes 7, legend title 7, legend
# text 6, panel letters 9 (LS), p-values 2. Set here so no panel re-overrides
# them smaller; each panel ALSO appends an explicit theme() (below) so SIRUP's
# own defaults / theme_void cannot silently shrink text.
theme_update(
  legend.position = "none",
  text = element_text(colour = "black"),
  axis.text = element_text(colour = "black", size = 7),
  axis.title = element_text(colour = "black", size = 7),
  legend.text = element_text(colour = "black", size = 6),
  legend.title = element_text(colour = "black", size = 7),
  plot.title = element_text(colour = "black", size = 8),
  strip.text = element_text(colour = "black", size = 8),
  plot.margin = margin(3, 3, 3, 3)
)

# Standard Fig-3 text sizes, appended to every panel so nothing (SIRUP theme
# defaults, theme_void, ...) overrides them smaller. `legend_pos`/`title_size`
# vary per panel.
fig_sizes <- function(legend_pos = "none", title_size = 8) {
  theme(
    plot.title  = element_text(colour = "black", size = title_size, hjust = 0.5),
    axis.title  = element_text(colour = "black", size = 7),
    axis.text   = element_text(colour = "black", size = 7),
    legend.title = element_text(colour = "black", size = 7),
    legend.text  = element_text(colour = "black", size = 6),
    legend.position = legend_pos,
    legend.key.size = grid::unit(0.1, "in")
  )
}

# Compact p-value label.
p_lab <- function(p) {
  vapply(p, function(x) {
    if (is.na(x)) return("P=NA")
    if (x < 1e-16) return("P<1e-16")
    paste0("P=", format(signif(x, 3), trim = TRUE, drop0trailing = TRUE))
  }, character(1))
}

# =========================================================================
# Read the two example Seurat objects (Tonsil 12 + Thymus 1)
# =========================================================================
message("Reading example objects: ", spec_tonsil$sample, " + ", spec_thymus$sample)
obj_tonsil <- readRDS(spec_tonsil$object_path)
obj_thymus <- readRDS(spec_thymus$object_path)

# =========================================================================
# LIVE panel a -- GEX marker maps (MS4A1/AICDA/CD3E), 3 cols x 2 rows
# =========================================================================
# No per-map title: the GENE is named by each map's right-side colorbar TITLE.
# Vertical "Tonsil"/"Thymus" side-labels sit left of each tissue row.
message("Panel a: GEX marker maps (live)")
a_genes <- c("MS4A1", "AICDA", "CD3E")
make_map <- function(spec, obj, gene) {
  if (!gene %in% rownames(obj[[spec$assay]])) return(ggplot() + theme_void())
  p <- spatialExpressionPlot(obj, features = gene, assay = spec$assay, layer = spec$layer,
                             image_scale = spec$image_scale, swap_coords = spec$swap_coords,
                             feature_colors = feature_colors, point_size = 0.3, point_alpha = 0.95)
  if (is.null(p)) return(ggplot() + theme_void())
  # spatialExpressionPlot maps expression to the COLOUR aesthetic; override the
  # white->red gradient with viridis and name the legend after the gene (a "Scale
  # already present" message is fine).
  p <- suppressMessages(p + ggplot2::scale_colour_viridis_c(name = gene))
  # Vertical colorbar on the RIGHT, sized (barheight) to ~ the map/tissue height
  # -- legend.key.height does NOT size a continuous colourbar, so set it via the
  # guide. Close to the plot; no title; axes hidden. Legend title (gene) 7pt.
  p + labs(title = NULL) +
    guides(colour = guide_colourbar(barheight = grid::unit(0.9, "in"),
                                    barwidth = grid::unit(0.07, "in"))) +
    fig_sizes(legend_pos = "right") +
    theme(axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
          plot.title = element_blank(), plot.margin = margin(2, 2, 2, 2),
          legend.box.spacing = grid::unit(2, "pt"),
          legend.title = element_text(size = 7), legend.text = element_text(size = 6))
}
# Vertical tissue side-label.
tissue_side <- function(txt) ggdraw() +
  draw_label(txt, angle = 90, size = 8, fontface = "plain", colour = "black")
a_row <- function(spec, obj) {
  maps <- plot_grid(plotlist = lapply(a_genes, function(g) make_map(spec, obj, g)), nrow = 1)
  plot_grid(tissue_side(spec$tissue), maps, ncol = 2, rel_widths = c(0.05, 1))
}
a_grid <- plot_grid(a_row(spec_tonsil, obj_tonsil), a_row(spec_thymus, obj_thymus), ncol = 1)

# =========================================================================
# Shared cell-type scheme for panels b + c: keep cTEC/mTEC as their own
# categories; fold only Myeloid/APC + Other stromal/vascular into "Other".
# =========================================================================
collapse_c <- function(ct) ifelse(ct %in% c("Myeloid/APC", "Other stromal/vascular"), "Other", ct)
ct_order_c <- c(setdiff(celltype_order, c("Myeloid/APC", "Other stromal/vascular")), "Other")
pal_c <- c(celltype_palette[setdiff(ct_order_c, "Other")], Other = "#737373")
# GC polygons to zoom panel b onto (ids are per example slice).
zoom_gcs <- list(Tonsil = c(3), Thymus = c(6))
vtx <- function(spec) { v <- fread(spec$polygon_path) %>% as.data.frame()
  pcol <- intersect(c("polygon", "polygon_id"), colnames(v))[1]; v$pg <- v[[pcol]]; v }

# =========================================================================
# LIVE panel b -- cell-type deconvolution pies, ZOOMED to example GCs
# =========================================================================
# Per-spot cell2location proportions as little pies over the H&E, cropped to the
# target GC polygons (Tonsil GC 3; Thymus eGCs 5,6,7). Myeloid/APC + stromal folded
# into "Other"; cTEC/mTEC kept (same scheme as panel c).
message("Panel b: GC-zoom deconvolution pies (live)")
make_pies <- function(spec, obj, gcs, pad_frac = 0.18) {
  proportions_path <- file.path(cell2location_dir, "results", spec$sample, "cell2location_proportions.csv")
  if (!file.exists(proportions_path)) { message("  MISSING pies: ", proportions_path); return(ggplot() + theme_void()) }
  proportions <- fread(proportions_path, check.names = FALSE) %>% as.data.frame()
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

  v <- vtx(spec); v <- v[v$pg %in% gcs, ]
  pad <- pad_frac * max(diff(range(v$x)), diff(range(v$y)))
  xr <- range(v$x) + c(-pad, pad); yr <- range(v$y) + c(-pad, pad)
  pie_data <- pie_data[pie_data$x >= xr[1] & pie_data$x <= xr[2] & pie_data$y >= yr[1] & pie_data$y <= yr[2], ]
  # radius ~ spot pitch so pies are consistently large (nearly touching) in both zooms
  cc <- as.matrix(pie_data[, c("x", "y")])
  pitch <- if (nrow(cc) > 1) { D <- as.matrix(dist(cc)); diag(D) <- Inf; stats::median(apply(D, 1, min)) } else diff(xr) * 0.05
  pie_radius <- 0.3 * pitch
  tissue_raster <- grDevices::as.raster(SeuratObject::GetImage(obj, mode = "raster", image = image_name))
  ggplot(pie_data, aes(x = x, y = y)) +
    annotation_raster(tissue_raster, xmin = 0, xmax = ncol(tissue_raster), ymin = 0, ymax = nrow(tissue_raster), interpolate = FALSE) +
    scatterpie::geom_scatterpie(aes(x = x, y = y, r = pie_radius), cols = pie_columns, color = NA, alpha = 0.95) +
    scale_fill_manual(values = pal_c, breaks = ct_order_c, name = "Cell type") +
    scale_y_reverse(limits = c(yr[2], yr[1]), expand = c(0, 0)) +
    scale_x_continuous(limits = xr, expand = c(0, 0)) +
    coord_fixed() + labs(title = spec$tissue, x = NULL, y = NULL) +
    theme_void(base_size = 8) +
    theme(plot.title = element_text(hjust = 0.5, size = 6.5, colour = "black"),
          legend.position = "none", plot.margin = margin(2, 2, 2, 2))
}
b_title <- ggdraw() + draw_label("GC cell type proportions", size = 8, fontface = "plain", colour = "black")
pies_plot <- plot_grid(
  b_title,
  plot_grid(make_pies(spec_tonsil, obj_tonsil, zoom_gcs$Tonsil, pad_frac = 0.18),
            make_pies(spec_thymus, obj_thymus, zoom_gcs$Thymus, pad_frac = 0.7), ncol = 2),
  ncol = 1, rel_heights = c(0.12, 1))

# ONE shared cell-type legend for BOTH b and c (cTEC/mTEC kept, Myeloid/stromal = Other).
cell_legend_src <- ggplot(data.frame(ct = factor(ct_order_c, levels = ct_order_c), y = 1),
                          aes(x = ct, y = y, fill = ct)) +
  geom_col() +
  scale_fill_manual(values = pal_c, breaks = ct_order_c, name = "Cell type") +
  theme(legend.position = "right",
        legend.text = element_text(size = 6),
        legend.title = element_text(size = 7),
        legend.key.size = grid::unit(0.09, "in"))
cell_legend <- cowplot::get_legend(cell_legend_src)

# =========================================================================
# LIVE panel c -- region cell-type composition STACKED BAR
# =========================================================================
# Mean cell2location composition per region (Tonsil GC, Tonsil non-GC, Thymus eGC,
# Thymus medulla, Thymus cortex) from compute_region_celltype_proportions.R. cTEC/mTEC
# kept; Myeloid/APC + stromal folded into "Other" (shared scheme with panel b).
message("Panel c: region composition stacked bar (live)")
region_order <- c("Tonsil GC", "Tonsil non-GC", "Thymus eGC", "Thymus medulla", "Thymus cortex")
rc <- fread(file.path(polygon_summaries_dir, "region_celltype_proportions.csv")) %>% as.data.frame() %>%
  mutate(ctc = collapse_c(celltype)) %>%
  group_by(region, ctc) %>% summarize(p = sum(mean_proportion), .groups = "drop") %>%
  group_by(region) %>% mutate(p = p / sum(p)) %>% ungroup()
rc$region <- factor(rc$region, levels = region_order)
rc$ctc <- factor(rc$ctc, levels = rev(ct_order_c))
comp_bar <- ggplot(rc, aes(region, p, fill = ctc)) +
  geom_col(width = 0.82, colour = "grey30", linewidth = 0.1) +
  scale_fill_manual(values = pal_c, breaks = ct_order_c, name = "Cell type") +
  scale_y_continuous(expand = c(0, 0)) +
  labs(x = NULL, y = "Mean proportion", title = "GC cell-type composition") +
  fig_sizes(legend_pos = "none") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 7),
        panel.grid.major.x = element_blank(),
        plot.title = element_text(size = 8, hjust = 0.5, colour = "black"))

# =========================================================================
# LIVE panel d -- 4x4 GC cross-correlation heatmap
# =========================================================================
# Pearson correlation of pseudobulk log2(CPM+1) between four spot groups:
# Tonsil GC, Thymus eGC, Tonsil non-GC, Thymus non-eGC. GC compartments should
# correlate strongly across tissues; non-GC areas less so. Matrix precomputed by
# 05_gc_crosscorrelation/scripts/compute_gc_crosscorrelation.R.
message("Panel d: GC cross-correlation heatmap (live)")
cc_path <- file.path(fig2_gex_dir, "05_gc_crosscorrelation", "analysis", "gc_crosscorrelation_matrix.csv")
cc <- fread(cc_path) %>% as.data.frame()
rownames(cc) <- cc$group; cc$group <- NULL
grp_levels <- c("Tonsil GC", "Tonsil non-GC", "Thymus eGC", "Thymus medulla", "Thymus cortex")
cc <- as.matrix(cc[grp_levels, grp_levels])
cc_long <- data.frame(
  row = factor(rep(grp_levels, times = length(grp_levels)), levels = grp_levels),
  col = factor(rep(grp_levels, each = length(grp_levels)), levels = grp_levels),
  r = as.vector(cc))
# keep the lower triangle + diagonal only (matrix is symmetric).
cc_long$i <- match(cc_long$row, grp_levels); cc_long$j <- match(cc_long$col, grp_levels)
cc_long <- cc_long[cc_long$i >= cc_long$j, ]
# Diverging fill centred (white) at 0.735, so the background correlations
# (Tonsil GC x Tonsil non-GC = 0.74 and Tonsil GC x Thymus cortex = 0.73) read white.
# White text only on the saturated red (high-r) tiles; black everywhere else
# (including the light-blue low-r tiles, which are too pale for white text).
cc_long$txtcol <- ifelse(cc_long$r > 0.88, "white", "black")
# Tile labels are the Pearson r only.
cc_long$lab <- sprintf("%.2f", cc_long$r)
d_plot <- ggplot(cc_long, aes(col, row, fill = r)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  geom_text(aes(label = lab, colour = txtcol), size = 2.2) +
  scale_colour_identity() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0.735, limits = c(min(cc_long$r), 1), name = "Pearson r") +
  scale_x_discrete(limits = grp_levels) +
  scale_y_discrete(limits = rev(grp_levels)) +
  coord_fixed() +
  labs(x = NULL, y = NULL, title = "GEX cross-correlation") +
  fig_sizes(legend_pos = "right") +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 30, hjust = 1, size = 7),
        axis.text.y = element_text(size = 7),
        legend.key.width = grid::unit(0.08, "in"),
        plot.title = element_text(size = 8, hjust = 0.5, colour = "black"),
        plot.subtitle = element_text(size = 4.4, hjust = 1, lineheight = 1.15, colour = "black"))

# =========================================================================
# LIVE panel e -- GC polygons (Tonsil | Thymus, side by side, minimal titles)
# =========================================================================
message("Panel e: GC polygons (live)")
make_polygons <- function(spec, obj, label_outside = FALSE) {
  polygons <- fread(spec$polygon_path) %>% as.data.frame()
  # Label color per tissue: black on the pale tonsil H&E, white on the darker thymus.
  label_col <- if (identical(spec$tissue, "Thymus")) "white" else "grey20"
  plotSpatialPolygons(object = obj, polygon = polygons, image_scale = spec$image_scale,
                      swap_coords = spec$swap_coords, polygon_alpha = 0.3, polygon_fill = "white",
                      polygon_color = "white", linewidth = 0.4, label = TRUE, label_by = "polygon",
                      label_size = 3.2, label_color = label_col,
                      label_outside = label_outside, label_offset = 0.03, label_leader = FALSE) +
    ggtitle(spec$tissue) +
    fig_sizes(legend_pos = "none", title_size = 6.5) +
    # Hide the leaking .sirup_y/x pixel-coord axes.
    theme(axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
          plot.margin = margin(2, 2, 2, 2))
}
# "Selected polygons" title above the two slices (each slice keeps its 6.5pt
# tissue name); title at the standard 8pt panel-title size.
poly_title <- ggdraw() + draw_label("Annotated GC polygons", size = 8, fontface = "plain", colour = "black")
poly_row <- plot_grid(
  poly_title,
  plot_grid(make_polygons(spec_tonsil, obj_tonsil, label_outside = FALSE),
            make_polygons(spec_thymus, obj_thymus, label_outside = TRUE), ncol = 2),
  ncol = 1, rel_heights = c(0.12, 1))

# =========================================================================
# LIVE panel f -- GC DEG volcano
# =========================================================================
# x = log2FC (ectopic thymic GC vs tonsil GC): +ve = higher in thymus eGC (the DEG is
# refit with tonsil as reference). Legend suppressed -- SHARES the gene-set legend with d.
message("Panel f: GC DEG volcano (live)")
deg <- fread(file.path(pseudobulk_dir, "tonsil_vs_ectopic_thymus_gc_gene_results.csv")) %>% as.data.frame()
deg$set <- "other"
deg$set[deg$gene %in% hallmark_ifna] <- "Type-I IFN"
deg$neglogp <- -log10(pmax(deg$padj, .Machine$double.xmin))
cap <- quantile(deg$neglogp[is.finite(deg$neglogp)], 0.999, na.rm = TRUE)
deg$neglogp <- pmin(deg$neglogp, cap)
deg_base <- deg[deg$set == "other", ]
deg_sets <- deg[deg$set != "other", ]
deg_sets$set <- factor(deg_sets$set, levels = names(set_colors))
# Label the strongest Hallmark IFN hits (biggest -log10 p AND FC) -- more of the
# strong genes, none of the marginal near-origin ones. Rank the thymus-up members
# by significance then |FC|, keep the top 12 past the FC/FDR thresholds.
# Label the strongest Hallmark IFN hits in BOTH directions: mostly the thymus-up
# ISGs, plus a few strongly tonsil-up Hallmark members (e.g. CD74) that are
# antigen-presentation rather than antiviral genes. All are orange (IFN set).
deg_hits <- deg_sets[abs(deg_sets$log2FC) >= 1 & deg_sets$padj < 0.05, ]
lab_pos <- deg_hits[deg_hits$log2FC > 0, ]; lab_pos <- head(lab_pos[order(-lab_pos$neglogp), ], 10)
lab_neg <- deg_hits[deg_hits$log2FC < 0, ]; lab_neg <- head(lab_neg[order(-lab_neg$neglogp), ], 4)
deg_labs <- rbind(lab_pos, lab_neg)
if (!"CD74" %in% deg_labs$gene && "CD74" %in% deg_sets$gene) {
  deg_labs <- rbind(deg_labs, deg_sets[deg_sets$gene == "CD74", ])
}
deg_labs <- deg_labs[!duplicated(deg_labs$gene), ]
f_plot <- ggplot() +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", linewidth = 0.25, colour = "grey60") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.25, colour = "grey60") +
  geom_point(data = deg_base, aes(log2FC, neglogp), colour = "grey80", size = 0.5, alpha = 0.4) +
  geom_point(data = deg_sets, aes(log2FC, neglogp, colour = set), size = 1.5, alpha = 0.9) +
  scale_colour_manual(values = set_colors, name = NULL,
                      labels = c("Type-I IFN" = "Type-I IFN\nassoc. genes")) +
  labs(x = expression(log[2] ~ "FC"), y = expression(-log[10] ~ p[adj]),
       title = "DEGs: Thymus eGC vs. Tonsil GC") +
  fig_sizes(legend_pos = "none") +
  # Type-I IFN key sits INSIDE the panel (lower-left) so no separate legend row is
  # needed and the bottom whitespace is trimmed.
  theme(panel.grid.minor = element_blank(),
        plot.title = element_text(size = 8, hjust = 0.5, colour = "black"),
        legend.position = c(0.02, 0.03), legend.justification = c(0, 0),
        legend.background = element_rect(fill = "white", colour = "black", linewidth = 0.2),
        legend.margin = margin(1.5, 2.5, 1.5, 2.5), legend.key = element_blank(),
        legend.text = element_text(size = 6), legend.key.size = grid::unit(0.1, "in"))
if (requireNamespace("ggrepel", quietly = TRUE) && nrow(deg_labs) > 0L) {
  f_plot <- f_plot + ggrepel::geom_text_repel(data = deg_labs, aes(log2FC, neglogp, label = gene, colour = set),
                                              size = 2, min.segment.length = 0, max.overlaps = 30,
                                              box.padding = 0.4, show.legend = FALSE)
}

# =========================================================================
# LIVE panel g -- curated Reactome GSEA from the panel-f DEG
# =========================================================================
# A focused, non-redundant set of Reactome pathways from fgsea on the moderated-t
# ranking of the same thymus-eGC-vs-tonsil-GC DEG. +NES = enriched in thymus eGC
# (purple), -NES = tonsil GC (green); point size = -log10 FDR.
message("Panel g: curated Reactome GSEA (live)")
fgsea_path <- file.path(pseudobulk_dir, "tonsil_vs_ectopic_thymus_gc_reactome_fgsea.csv")
if (!file.exists(fgsea_path)) {
  warning("Missing Reactome fgsea CSV: ", fgsea_path)
  g_plot <- ggplot() + theme_void()
} else {
  gsea <- fread(fgsea_path) %>% as.data.frame()
  # 3 thymus-enriched cytokine axes (IL-6/IFN/IL-4-13) + 6 tonsil-GC machinery
  # terms. Matched to the fgsea pathway names by fixed substring (most significant
  # match kept).
  curated <- c("Interferon alpha/beta signaling", "Interleukin-6 family signaling",
               "Interleukin-4 and Interleukin-13 signaling", "Class I MHC mediated antigen processing",
               "MHC class II antigen presentation", "Signaling by the B Cell Receptor (BCR)",
               "Cell Cycle, Mitotic", "Translation", "Respiratory electron transport")
  glab <- c("Type-I IFN (IFN-α/β)", "IL-6 family signaling", "IL-4/IL-13 signaling",
            "MHC class I antigen presn.", "MHC class II antigen presn.", "B-cell receptor signaling",
            "Cell cycle (mitotic)", "Translation", "OXPHOS")
  sel <- do.call(rbind, lapply(seq_along(curated), function(i) {
    m <- gsea[grepl(curated[i], gsea$pathway, fixed = TRUE), , drop = FALSE]
    m <- m[order(m$padj), ][1, ]
    data.frame(label = glab[i], NES = m$NES, padj = m$padj, size = m$size)
  }))
  sel <- sel[order(sel$NES), ]
  sel$label <- factor(sel$label, levels = sel$label)
  sel$nlp <- -log10(pmax(sel$padj, .Machine$double.xmin))
  g_plot <- ggplot(sel, aes(NES, label)) +
    geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
    geom_segment(aes(x = 0, xend = NES, y = label, yend = label), colour = "grey75", linewidth = 0.4) +
    geom_point(aes(size = nlp, fill = NES), shape = 21, colour = "grey25", stroke = 0.3) +
    scale_fill_gradient2(low = tissue_colors[["Tonsil"]], mid = "white", high = tissue_colors[["Thymus"]],
                         midpoint = 0, name = "NES") +
    scale_size_continuous(range = c(1.2, 4.3), name = expression(-log[10] ~ FDR)) +
    scale_x_continuous(expand = expansion(mult = 0.08)) +
    labs(x = "NES  (+ thymus eGC  /  − tonsil GC)", y = NULL, title = "GSEA") +
    fig_sizes(legend_pos = "right") +
    theme(panel.grid.minor = element_blank(),
          axis.text.y = element_text(size = 7, colour = "black"),
          plot.title = element_text(size = 8, hjust = 0.5, colour = "black"),
          legend.key.height = grid::unit(0.12, "in"), legend.key.width = grid::unit(0.08, "in"),
          legend.box.spacing = grid::unit(2, "pt"))
}

# =========================================================================
# Assemble Figure 2
# =========================================================================
message("Composing Figure 2")

# Row 1: a GEX maps (full width; vertical tissue side-labels built into a_grid).
r1 <- plot_grid(a_grid, ncol = 1, labels = c("a"), label_size = LS, label_fontface = "bold")

# Row 2: b GC polygons | c GEX cross-correlation. poly_row keeps the wider
# share; the heatmap keeps ~45.5% of the sheet width.
r2 <- plot_grid(poly_row, d_plot, ncol = 2, rel_widths = c(1.2, 1),
                labels = c("b", "c"), label_size = LS, label_fontface = "bold")

# Row 3: d whole-tissue pies (WIDER) | shared cell-type legend | e region
# composition stacked bar. rel_widths tuned for the wide legend + the bar panel.
r3 <- plot_grid(pies_plot, cell_legend, comp_bar, ncol = 3, rel_widths = c(1.8, 0.6, 1.3),
                labels = c("d", "", "e"), label_size = LS, label_fontface = "bold")

# Row 4: f DEG volcano | g curated GSEA (g wider for the pathway labels).
r4 <- plot_grid(f_plot, g_plot, ncol = 2, rel_widths = c(1, 1.2),
                labels = c("f", "g"), label_size = LS, label_fontface = "bold")

# Absolute pt text sizes are unchanged by these relative dims -- only the panel
# drawing areas scale.
grid <- plot_grid(r1, r2, r3, r4, ncol = 1,
                  rel_heights = c(2.2, 1.65, 1.4, 1.64))

out_dir <- file.path(subfigure_dir, "analysis")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_pdf <- file.path(out_dir, "fig2_gex.pdf")
out_png <- file.path(out_dir, "fig2_gex.png")
# Sheet height 8.45 in; rows a-e scale ~1.226 in per rel unit.
ggsave(out_pdf, grid, width = 6.5, height = 8.45, units = "in", bg = "white", device = cairo_pdf)
ggsave(out_png, grid, width = 6.5, height = 8.45, units = "in", dpi = 300, bg = "white", type = "cairo")
message("Wrote Figure 2:\n  ", out_pdf, "\n  ", out_png)
