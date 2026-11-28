#!/usr/bin/env Rscript

# Build the Figure 4 (spatial BCR) panels by LOADING each analysis output and
# REPLOTTING here, so figure appearance can change without re-running analyses.
# Four stories, panels a-k (panel e trees are copied from step 12):
#   a  GC maps coloured by distinct BCRs (raw + per-spot)     story 1
#   b  Clonal dominance side-by-side pies                     story 1
#   c  BASELINe sigma dotplot (thymus vs tonsil, CDR/FWR)     story 2
#   d  BASELINe per-GC densities (solid lines)                story 2
#   e  Example clone trees + spatial (copied from step 12)
#   f  Tree shape: trunk length, mean SHM, clonal spread      story 3
#   g  Join-count autocorrelation of expanded clones          story 3/4
#   h  Patristic vs physical distance (coloured by tissue)    story 4
#   i  Same- vs different-GC patristic distance               story 4
#   j  Expanded-clone GC membership (no/single/multi GC)      story 1/3
#   k  Multi-GC clones: #GCs density + GC pair distances      story 3
#
# Spatial maps (a, b, e) use Thymus 2 + Tonsil 16; distribution panels pool all
# samples per tissue.
#
# Reads the two per-tissue multi-sample objects (one holding both thymus slices,
# one holding the six tonsil sections) and the fig_4_bcr/<step>/analysis outputs.
# Object panels (a BCR+AICDA maps, b distinct-BCR GC maps, c dominance bars, d
# tree+spatial pairs) read the per-tissue object and SELECT the section by passing
# `images = <section_sample>` to the SIRUP plot function.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
  library(scales)
  library(tibble)
  library(shazam)
  library(cowplot)
  library(patchwork)
  library(ggh4x)
  library(ggplotify)
  library(dowser)   # attach before SIRUP load_all so sampleClones/getTrees (panel d
                    # downsampling) do not trigger a mid-render namespace load during
                    # SIRUP's dev-namespace function lookup
})

# Exact data-panel size (via ggh4x::force_panelsizes) so every quantitative panel
# matches. All quantitative panels are rendered together in ONE PDF (quant_block)
# so a single draw_image scale keeps these absolute sizes consistent on the sheet.
# every quantitative data panel (e, f, the four g plots, h) is the SAME size.
panel_w <- grid::unit(1.05, "in")
panel_h <- grid::unit(0.9, "in")

paths_file <- Sys.getenv("MS_FIG3_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R"))
if (!file.exists(paths_file)) {
  paths_file <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R")
}
source(paths_file)

if (identical(Sys.getenv("SIRUP_INSTALLED", ""), "1")) {
  library(SIRUP)
} else {
  devtools::load_all(sirup_path, quiet = TRUE)
set.seed(74727L)  # reproducibility seed (SIRUP)
}


panels_dir <- file.path(new_subfigure_dir, "analysis", "panels")
dir.create(panels_dir, recursive = TRUE, showWarnings = FALSE)

# ---- multisample object access -------------------------------------------
# The two per-tissue objects hold ALL of a tissue's sections. Read each tissue's
# object once and cache it; select a section by passing `images = <sample>` to the
# SIRUP plot function. tissue key is "thymus"/"tonsil".
tissue_of <- function(ds) if (grepl("thymus", ds)) "thymus" else "tonsil"
tissue_cap <- function(tissue) if (identical(tissue, "thymus")) "Thymus" else "Tonsil"

.shm_cache <- new.env(parent = emptyenv())
get_shm <- function(tissue) {
  if (is.null(.shm_cache[[tissue]])) {
    .shm_cache[[tissue]] <- readSIRUP(file.path(shm_dir, paste0(tissue, "_sirup_shm.rds")))
  }
  .shm_cache[[tissue]]
}
.dom_cache <- new.env(parent = emptyenv())
get_dom <- function(tissue) {
  if (is.null(.dom_cache[[tissue]])) {
    .dom_cache[[tissue]] <- readSIRUP(file.path(dominance_dir, paste0(tissue, "_sirup_dominance.rds")))
  }
  .dom_cache[[tissue]]
}
# Per-tissue GC metrics table (step 04 writes "<Tissue>_gc_metrics.csv", a COMBINED
# table over that tissue's sections with a `dataset` column). Read + filter to one
# section to get that section's per-GC table.
gc_metrics_for <- function(ds) {
  tissue <- tissue_of(ds)
  read_csv(file.path(gc_metrics_dir, paste0(tissue_cap(tissue), "_gc_metrics.csv")),
           show_col_types = FALSE) %>%
    filter(as.character(dataset) == ds)
}

# ---- shared style -------------------------------------------------------
tissue_colors <- c(thymus = "#7B3294", tonsil = "#008837")
tissue_labels <- c(thymus = "Thymus", tonsil = "Tonsil")
metric_map_fill <- c("#FFFFFF", "#000080")  # white -> navy sequential (matches the supp GC maps)
map_sample_thymus <- "mg_thymus_slice1"
map_sample_tonsil <- "engblom_tonsil_section_12"
# Panel a expression gene: AICDA (default) or CD20 (gene MS4A1). Set FIG3_A_VARIANT=cd20.
a_variant <- tolower(Sys.getenv("FIG3_A_VARIANT", "aicda"))
if (a_variant == "cd20") {
  a_gene <- "MS4A1"; a_label <- "CD20"; out_suffix <- "_cd20"
} else {
  a_gene <- "AICDA"; a_label <- "AICDA"; out_suffix <- ""
}
# Outline/highlight colour for panels b & d (b: polygon outline; d: polygon
# outline + GC highlight fill). Default WHITE, to read over the (brightened) H&E
# and match the supp GC maps. Set FIG4_OUTLINE_COLOR (e.g. "black") to override
# both and write a colour-suffixed figure so variants can be compared.
fig4_outline_col <- Sys.getenv("FIG4_OUTLINE_COLOR", "")
b_outline_col   <- if (nzchar(fig4_outline_col)) fig4_outline_col else "white"
d_outline_col   <- if (nzchar(fig4_outline_col)) fig4_outline_col else "white"
d_highlight_col <- if (nzchar(fig4_outline_col)) fig4_outline_col else "white"
if (nzchar(fig4_outline_col)) out_suffix <- paste0(out_suffix, "_", fig4_outline_col)
theme_set(theme_bw(base_size = 8))
# All text/labels black (theme_bw uses grey for axis text by default).
theme_update(
  legend.position = "none",
  text = element_text(colour = "black"),
  axis.text = element_text(colour = "black", size = 7),
  axis.title = element_text(colour = "black", size = 7),
  legend.text = element_text(colour = "black"),
  legend.title = element_text(colour = "black"),
  plot.title = element_text(colour = "black"),
  strip.text = element_text(colour = "black", size = 8),
  # Tighter margins so stacked panels sit closer together.
  plot.margin = margin(3, 3, 3, 3)
)

save_pdf_png <- function(plot, path_no_ext, width, height) {
  # cairo_pdf so Unicode glyphs (e.g. sigma in "Per-GC σ") render instead of
  # dropping out with the base pdf() device.
  ggsave(paste0(path_no_ext, ".pdf"), plot, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(path_no_ext, ".png"), plot, width = width, height = height, dpi = 300, type = "cairo")
}

# Force every line/path layer of a plot to a solid linetype (panel d).
force_solid_lines <- function(plot) {
  for (i in seq_along(plot$layers)) {
    geom <- plot$layers[[i]]$geom
    if (inherits(geom, "GeomLine") || inherits(geom, "GeomPath") || inherits(geom, "GeomDensity")) {
      plot$layers[[i]]$aes_params$linetype <- "solid"
      plot$layers[[i]]$mapping$linetype <- NULL
    }
  }
  plot + guides(linetype = "none")
}

# Force a coord_fixed spatial plot (plotReceptorsExpression / plotSpatialPolygons)
# to an EXACT image width (inches); height follows the data aspect so the H&E is
# not distorted. Replaces the plot's coord_fixed with coord_cartesian(expand=FALSE)
# over the same ranges, then pins the panel size.
# Prints the resulting box so sizes are verifiable from the log, not by cropping.
fix_map_box <- function(p, width_in, tag = "") {
  pp  <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]
  asp <- diff(pp$x.range) / diff(pp$y.range)
  message(sprintf("  map box [%s]: %.2f x %.2f in (aspect %.2f)", tag, width_in, width_in / asp, asp))
  p +
    coord_cartesian(xlim = pp$x.range, ylim = pp$y.range, expand = FALSE) +
    ggh4x::force_panelsizes(cols = grid::unit(width_in, "in"),
                            rows = grid::unit(width_in / asp, "in"))
}

order_tissue <- function(df) {
  df %>% mutate(
    tissue = factor(tissue, levels = c("thymus", "tonsil")),
    tissue_label = factor(tissue_labels[as.character(tissue)], levels = c("Thymus", "Tonsil"))
  )
}

# Compact p-value label: up to 3 decimal places; switch to scientific notation
# (3 significant figures) only when the value is below 0.001. "P<1e-16" below the
# display floor.
p_lab <- function(p) {
  vapply(p, function(x) {
    if (is.na(x)) return("P=NA")
    if (x < 1e-16) return("P<1e-16")
    if (x >= 1e-3) {
      paste0("P=", format(round(x, 3), trim = TRUE, drop0trailing = TRUE, scientific = FALSE))
    } else {
      paste0("P=", formatC(signif(x, 3), format = "e", digits = 2))
    }
  }, character(1))
}

# Upper/lower boxplot whisker (extreme value within 1.5*IQR). Used to place the
# comparison bracket just above the whisker and cap the y-axis there, so hidden
# outliers do not inflate the headroom above the boxes.
wtop <- function(x) { x <- x[is.finite(x)]; q <- stats::quantile(x, c(.25, .75)); m <- x[x <= q[[2]] + 1.5 * (q[[2]] - q[[1]])]; if (length(m)) max(m) else max(x) }
wbot <- function(x) { x <- x[is.finite(x)]; q <- stats::quantile(x, c(.25, .75)); m <- x[x >= q[[1]] - 1.5 * (q[[2]] - q[[1]])]; if (length(m)) min(m) else min(x) }

# =========================================================================
# Panel a (new) -- BCR presence (rings) + AICDA expression (spot fill)
# =========================================================================
# Every panel is composed live with cowplot (no save-to-PDF then magick reload):
# a/b spatial maps, c pies, d trees, and all boxplots are kept as ggplot objects.
pie_objs <- list()
a_plots <- list()
b_plots <- list()
a_fill_vals <- list()  # AICDA values per sample -> shared panel-a colour scale
for (ds in c(map_sample_thymus, map_sample_tonsil)) {
  message("Panel a: BCR presence + AICDA -- ", ds)
  # MULTISAMPLE: read the per-tissue SHM object, plot ONLY this section (images=ds).
  sirup_object <- get_shm(tissue_of(ds))
  tissue_key <- tissue_of(ds)
  # AICDA lives in the imputed `alra` assay (only a `data` layer). All BCRs are
  # IGH, so grouping on locus draws every BCR spot as one ring colour.
  expr_plot <- plotReceptorsExpression(
    sirup_object, slot = "bcr", group = "locus",
    gene = a_gene, assay = "alra", layer = "data",
    colors = c(IGH = "#1E90FF"),
    feature_colors = c("grey85", "#F5C518"),
    receptor_size = 0.48, receptor_stroke = 0.5, receptor_alpha = 0.5,
    # alpha = 1 so overlapping discs don't create a concentric-ring artifact at
    # the small compose size (opaque fill; proper fix would size discs to spots).
    feature_size = 0.8, feature_alpha = 1.0,
    receptor_legend_title = "BCR",
    image_scale = image_scale, swap_coords = FALSE, show_receptor_legend = TRUE,
    images = ds
  ) +
    ggtitle(if (tissue_key == "thymus") "Thymus" else "Tonsil") +
    theme(plot.title = element_text(size = 8),
          legend.title = element_text(size = 7), legend.text = element_text(size = 6),
          legend.key.width = unit(0.1, "in"), legend.key.height = unit(0.22, "in")) +
    # BCR key reads "sampled" (not the locus value); AICDA colourbar on top,
    # BCR shape legend below.
    scale_shape_manual(values = c(IGH = 21), labels = c(IGH = "sampled"),
                       name = "BCR", drop = FALSE) +
    guides(fill = guide_colorbar(order = 1, title = a_label),  # AICDA colourbar (fill aesthetic)
           color = "none",
           shape = guide_legend(order = 2,
             override.aes = list(color = "#1E90FF", fill = NA, stroke = 0.5)))
  sp_a <- getSpatial(sirup_object, ds); SeuratObject::DefaultAssay(sp_a) <- "alra"
  av <- SeuratObject::FetchData(sp_a, vars = a_gene, layer = "data")[[1]]
  a_fill_vals[[ds]] <- av[is.finite(av) & av > 0]
  a_plots[[ds]] <- expr_plot   # placed live in the compose (no save/magick reload)
}

# Shared panel-a AICDA colour scale (common limits) so ONE legend serves both maps,
# and make the legend horizontal so it fits in a thin band between the two maps.
a_flim <- range(unlist(a_fill_vals), na.rm = TRUE)
for (ds in names(a_plots)) {
  a_plots[[ds]] <- a_plots[[ds]] +
    scale_fill_gradientn(colors = c("grey85", "#F5C518"), limits = a_flim, name = a_label) +
    theme(legend.direction = "vertical", legend.box = "vertical",
          legend.key.width = unit(0.1, "in"), legend.key.height = unit(0.22, "in"))
}

# =========================================================================
# Panel b -- GC maps coloured by total distinct BCRs (fill scale starts at 0)
# =========================================================================
a_metrics <- c(n_distinct_bcrs = "Distinct\nBCRs")  # 2-line title keeps the b colourbar narrow

for (ds in c(map_sample_thymus, map_sample_tonsil)) {
  message("Panel a: ", ds)
  # MULTISAMPLE: per-tissue SHM object; GC metrics come from the COMBINED per-tissue
  # table filtered to this section; the section is selected with images=ds.
  sirup_object <- get_shm(tissue_of(ds))
  gc_tab <- gc_metrics_for(ds) %>%
    transmute(polygon = as.character(polygon_id), !!!syms(names(a_metrics)))
  sirup_object <- setAnalysis(sirup_object, "bcr_fig_a", gc_tab)

  # Thymus eGCs are small and crowded, so place their labels OUTSIDE the polygons
  # (fanned out with leader lines); the tonsil GCs are large enough to keep the
  # label inside.
  b_outside <- grepl("thymus", ds)
  for (metric_name in names(a_metrics)) {
    map_plot <- plotSpatialPolygons(
      sirup_object,
      fill_analysis = "bcr_fig_a",
      fill_column = metric_name,
      analysis_fill = metric_map_fill,
      polygon_alpha = 0.75,
      polygon_color = b_outline_col,
      linewidth = 0.3,
      label = FALSE,
      label_size = 3,
      label_color = "black",
      label_outside = b_outside,
      label_offset = 0.03,
      label_leader = FALSE,
      images = ds
    ) +
      # Anchor the colour scale at 0 so counts are comparable across samples.
      scale_fill_gradient(low = metric_map_fill[1], high = metric_map_fill[2],
                          limits = c(0, NA), name = unname(a_metrics[[metric_name]])) +
      ggtitle(if (grepl("thymus", ds)) "Thymus" else "Tonsil") +
      theme(legend.position = "right", plot.title = element_text(size = 8),
            legend.title = element_text(size = 7), legend.text = element_text(size = 6),
            legend.key.width = unit(0.12, "in"), legend.key.height = unit(0.28, "in"))
    b_plots[[ds]] <- map_plot   # placed live in the compose (no save/magick reload)
  }
}

# =========================================================================
# Panel c -- clonal dominance, STACKED BARS (stacked_bar mode), top 6 GCs
# =========================================================================
for (ds in c(map_sample_thymus, map_sample_tonsil)) {
  message("Panel c: dominance stacked bars (top 6) -- ", ds)
  # The six largest GCs (most BCR sequences), ordered by receptor count. Select
  # from the COMBINED per-tissue table filtered to this section.
  top6_gcs <- gc_metrics_for(ds) %>%
    arrange(desc(n_bcr_sequences)) %>%
    slice_head(n = 6) %>%
    pull(polygon_id) %>%
    as.character()
  # MULTISAMPLE: read the per-tissue dominance object; its dominance analysis holds
  # every section. polygon_val = this section's (globally-unique) top-6 GCs selects
  # the section, so stacked_bar mode (which ignores `images`) is section-correct.
  sirup_object <- get_dom(tissue_of(ds))
  dominance_result <- getAnalysis(sirup_object, "gc_clonal_dominance")
  # One stacked bar per GC; bar height = 100%, stacked by clone in dominance order
  # (a tall single-colour segment = a dominant clone). No legend (100+ clones) --
  # colour spread conveys polyclonality.
  x_lab <- if (grepl("thymus", ds)) "eGC" else "GC"   # thymus GCs are ectopic
  bar_plot <- plotSpatialPolygonPies(
    dominance_result,
    object = sirup_object,
    fill = "clone_id",
    mode = "stacked_bar",
    top_n = 8,
    label_top_n = 0,
    polygon_val = top6_gcs,
    pie_order = "receptors"
  ) +
    ggplot2::labs(x = x_lab, y = "% BCRs",
                  title = if (grepl("thymus", ds)) "Thymus eGC clonal dominance" else "Tonsil GC clonal dominance") +
    ggplot2::theme(
      legend.position = "none",
      plot.title = ggplot2::element_text(size = 8, colour = "black", hjust = 0.5),
      axis.text = ggplot2::element_text(size = 6, colour = "black"),
      axis.title.x = ggplot2::element_text(size = 7, colour = "black"),
      axis.title.y = ggplot2::element_text(size = 7, colour = "black", margin = ggplot2::margin(r = 1)),
      plot.margin = ggplot2::margin(1, 2, 1, 2)
    )
  # Bar x-labels: stored polygon ids are composite "<sample>::<id>"; show just the
  # GC number (plotSpatialPolygonPies labels bars by the composite id).
  .barlabs <- ggplot2::layer_scales(bar_plot)$x$get_labels()
  bar_plot <- bar_plot + ggplot2::scale_x_continuous(
    breaks = seq_along(.barlabs), labels = sub("^.*::", "", .barlabs),
    expand = ggplot2::expansion(add = 0.6))
  pie_objs[[ds]] <- bar_plot   # plain ggplot; height forced to match panel b in the compose
}

# =========================================================================
# Panel d -- example clone trees + spatial, rendered LIVE (no magick)
# =========================================================================
message("Panel d: example clone trees (live)")
cluster_colors <- c(
  cluster_1 = "#E69F00", cluster_2 = "#56B4E9", cluster_3 = "#009E73",
  cluster_4 = "#F0E442", cluster_5 = "#0072B2", cluster_6 = "#D55E00",
  cluster_7 = "#CC79A7", cluster_8 = "#332288"
)
# prepared_paired_trees.rds is a LIST of (tissue, sample) plot jobs; each job has
# $clone_ids ordered by clone size. Panels d/e show the representative lineages.
# The representative clones are found by their junction sequences, not by clone number,
# because the clone numbers change when the clones are rebuilt.
#   thymus (slice 1): IGHV5-51 / IGHJ5, junction CARVTSSGLDTFDLDFDPW
#   tonsil (section 12): IGHV3-23 / IGHJ4, junction CAKENYDFWSGYSSGAFDYW (the largest tonsil clone)
repr_junctions <- list(
  mg_thymus_slice1 = c("TGTGCAAGAGTTACAAGTTCGGGTCTGGACACGTTCGACCTCGATTTCGACCCCTGG",
                       "TGTGCAAGACTTACAAGTTCGGGTCTGGACACGTTCGACCTCGATTTCGACCCCTGG",
                       "TGTGCAAGAGTTACAAGTTCGGGTCTGGACACGTTCGACCTCGATTTCGACCCCTCG"),
  engblom_tonsil_section_12 = c("TGTGCGAAAGAAAATTACGATTTTTGGAGTGGCTATTCGTCGGGGGCGTTTGACTACTGG",
                                "TGTGCGAAAGAAAATTATGATTTTTGGAGTGGTTATTCGTCGGGGGCGTTTGACTACTGG",
                                "TGTGCGAAAGAAAATTATGACTTTTGGAGTGGTTATTCGTCGGGGGCGTTTGACTACTGG"))
tree_jobs <- readRDS(file.path(tree_spatial_dir, "prepared_paired_trees.rds"))
map_sections <- c(map_sample_thymus, map_sample_tonsil)
tree_plots <- list()
repr_clone_by_sample <- list()   # clone per section; reused by panel e
for (job in tree_jobs) {
  if (!(job$sample %in% map_sections)) next
  # MULTISAMPLE: pass the whole per-tissue object; restrict the spatial panel to
  # this section with images=job$sample (plotSpatialCloneTreePairs keys spatial
  # tips by (sample, barcode)).
  sirup_object <- get_shm(job$tissue)
  rec_all <- getReceptors(sirup_object, slot = "bcr")
  hits <- as.character(rec_all$clone_id[rec_all$junction %in% repr_junctions[[job$sample]]])
  want <- if (length(hits)) names(which.max(table(hits))) else NULL
  clone_val <- if (!is.null(want) && want %in% as.character(job$clone_ids)) {
    want
  } else {
    warning("Panel d: representative clone ", want, " for ", job$sample,
            " is not among plotted clones; falling back to largest.")
    as.character(job$clone_ids[[1]])
  }
  repr_clone_by_sample[[job$sample]] <- clone_val
  message("  clone tree: ", job$sample, " / clone ", clone_val)
  # Only THIS section's GC polygons on the spatial panel (not every section's).
  sec_gcs <- as.character(gc_metrics_for(job$sample)$polygon_id)
  # Down-sample this clone to <=100 tips, balanced over GC vs non-GC sequences, then
  # rebuild its tree before plotting (dowser::sampleClones + getTrees). GC membership
  # is mapped onto the tips from the object's receptor polygon_id (join on
  # tissue_seq_id, which is the tree tip id here).
  repr_sub <- job$sample_trees[as.character(job$sample_trees$clone_id) == clone_val, , drop = FALSE]
  .rec <- getReceptors(sirup_object, slot = "bcr")
  .ix <- match(repr_sub$data[[1]]@data$sequence_id, .rec$tissue_seq_id)
  .tip_gc <- !is.na(.rec$polygon_id[.ix])
  repr_sub$data[[1]]@data$in_gc <- factor(ifelse(.tip_gc, "GC", "non-GC"), levels = c("GC", "non-GC"))
  # in_sample: is the tip in the PLOTTED section? Balancing on it keeps more in-section
  # tips so the spatial clone panel (this section only) shows more points.
  .tip_sample <- as.character(.rec$sample[.ix])
  repr_sub$data[[1]]@data$in_sample <- factor(ifelse(.tip_sample == job$sample, "in_sample", "other"),
                                              levels = c("in_sample", "other"))
  set.seed(74727L)
  repr_sub <- dowser::sampleClones(repr_sub, size = 100, group = c("in_gc", "in_sample"))
  repr_sub <- dowser::getTrees(repr_sub, build = "pml", sub_model = "HKY", nproc = 4)
  pair <- plotSpatialCloneTreePairs(
    trees = repr_sub, object = sirup_object, slot = "bcr", clone_val = clone_val,
    images = job$sample,
    polygons = TRUE, polygon_val = sec_gcs, polygon_fill = d_highlight_col, polygon_color = d_outline_col,
    id = "sequence_id", sequence_id = "tissue_seq_id", clone = "clone_id",
    color_by = "plot_cluster", palette = cluster_colors,
    shape_by = "Section", shape_values = job$section_shapes,
    image_scale = image_scale, swap_coords = job$swap_coords, zoom = FALSE,
    title = FALSE, tree_tip_size = 1.06, spatial_tip_size = 0.75,
    tree_linewidth = 0.38, tip_stroke = 0.45, treescale_fontsize = 7 / ggplot2::.pt,
    treescale_position = "midleft", show_spatial_legend = FALSE, nproc = 1
  )
  # plotSpatialCloneTreePairs returns list(clone -> list(tree, spatial_clone,...)).
  inner <- pair[[1]]
  # Add a little vertical headroom so the top/bottom tip points of large trees (e.g.
  # the 310-tip thymus clone) are not clipped at the panel edge.
  inner$tree <- inner$tree + ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = 0.04))
  clone_grid <- plot_grid(inner$tree, inner$spatial_clone, ncol = 2, rel_widths = c(1.2, 1))
  tissue_key <- job$tissue
  tree_plots[[tissue_key]] <- clone_grid
}

# =========================================================================
# Panel e -- whole-tissue BASELINe selection density (thymus vs tonsil)
# =========================================================================
message("Panel c: whole-tissue BASELINe density")
baseline_tissue <- readRDS(file.path(baseline_dir, "baseline_grouped_tissue.rds"))
c_plot <- plotBaselineDensity(
  baseline_tissue,
  idColumn = "baseline_group",
  groupColumn = "baseline_group",
  colorElement = "id",
  colorValues = tissue_colors,
  facetBy = "region",
  sigmaLimits = c(-3, 3),
  silent = TRUE
) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  coord_cartesian(xlim = c(-2, 2)) +
  facet_wrap(~ region, nrow = 1, labeller = as_labeller(toupper)) +
  scale_color_manual(values = tissue_colors, labels = tissue_labels, name = "Tissue") +
  labs(title = NULL, x = "BASELINe selection score (Σ)", y = "Density") +
  # Match theme_bw look of the other panels (plotBaselineDensity sets its own theme).
  theme_bw(base_size = 8) +
  theme(legend.position = "none",
        plot.title = element_text(hjust = 0.5, face = "bold", size = 8),
        text = element_text(colour = "black"),
        axis.text = element_text(colour = "black", size = 7),
        axis.title = element_text(colour = "black", size = 7, lineheight = 0.85),
        strip.text = element_text(colour = "black", size = 8),
        plot.margin = margin(9, 3, 3, 3))
# Draw the thymus selection density line ON TOP of tonsil. The density is one
# GeomLine grouped by baseline_group (a character, so factorized alphabetically ->
# thymus first/bottom, tonsil last/top). Make thymus the LAST factor level so its
# line is the last group drawn (on top).
.thymus_on_top <- function(d) {
  if (is.data.frame(d) && "baseline_group" %in% names(d))
    d$baseline_group <- factor(as.character(d$baseline_group), levels = c("tonsil", "thymus"))
  d
}
c_plot$data <- .thymus_on_top(c_plot$data)
for (.i in seq_along(c_plot$layers)) c_plot$layers[[.i]]$data <- .thymus_on_top(c_plot$layers[[.i]]$data)
# Native BASELINe group comparison (thymus vs tonsil), one P per region, placed
# top-right of each facet (the empty side of both density curves).
e_test <- shazam::testBaseline(baseline_tissue, groupBy = "baseline_group") %>%
  mutate(lab = p_lab(pvalue))
c_plot <- c_plot +
  # CDR p-value on the LEFT half (axis starts at -2) so it is not clipped; FWR stays
  # top-right where its curves leave space.
  geom_text(data = dplyr::filter(e_test, region == "cdr"),
            aes(x = -2, y = Inf, label = lab), hjust = 0, vjust = 1.6, size = 2, inherit.aes = FALSE) +
  geom_text(data = dplyr::filter(e_test, region == "fwr"),
            aes(x = Inf, y = Inf, label = lab), hjust = 1.08, vjust = 1.6, size = 2, inherit.aes = FALSE)
# Manual tissue legend inside the CDR facet, top-left (negative) side. Positions are
# scaled to the CDR panel's actual y-range so the two entries are well separated (not
# squashed) regardless of how tall the density peaks are.
# anchor the legend near density = 5 on the y-axis (sits below the top-left p-value);
# wider gap between the two entries so the Thymus/Tonsil labels do not touch
e_leg_y <- c(5, 3.4)
e_leg_key <- data.frame(region = "cdr", x = -1.95, xend = -1.78,
                        y = e_leg_y, tissue = c("thymus", "tonsil"))
e_leg_txt <- data.frame(region = "cdr", x = -1.72, y = e_leg_y,
                        lab = c("Thymus", "Tonsil"), tissue = c("thymus", "tonsil"))
c_plot <- c_plot +
  geom_segment(data = e_leg_key, aes(x = x, xend = xend, y = y, yend = y, color = tissue),
               linewidth = 1, inherit.aes = FALSE, show.legend = FALSE) +
  geom_text(data = e_leg_txt, aes(x = x, y = y, label = lab, color = tissue),
            hjust = 0, vjust = 0.5, size = 2.4, fontface = "bold",
            inherit.aes = FALSE, show.legend = FALSE)
c_plot <- force_solid_lines(c_plot)
save_pdf_png(c_plot, file.path(panels_dir, "c_baseline_density_tissue"), 2.6, 3.2)

# =========================================================================
# Panel f -- heavy-chain V-gene usage of GC clones, top 12 genes (thymus vs tonsil).
# Full 48-gene version lives in supplementary figure 4; this is the top-12 subset.
# Each clone counted once (unit = tissue x clone_id); % of that tissue's GC clones
# using each gene. Reads the per-GC-clone V-call table from supp_04_v_gene_usage.
# =========================================================================
message("Panel f: top-12 V-gene usage of GC clones")
vgene_clones <- read_tsv(file.path(vgene_dir, "gc_clones_v_call.tsv"), show_col_types = FALSE) %>%
  mutate(tissue = tolower(tissue))
vgene_usage <- vgene_clones %>%
  count(tissue, gene = v_gene, name = "n_clones") %>%
  tidyr::complete(tissue, gene, fill = list(n_clones = 0)) %>%
  group_by(tissue) %>% mutate(pct = 100 * n_clones / sum(n_clones)) %>% ungroup()
# top 12 genes by combined usage
vgene_top <- vgene_usage %>% group_by(gene) %>% summarise(tot = sum(pct), .groups = "drop") %>%
  arrange(desc(tot)) %>% slice_head(n = 12) %>% pull(gene)
vgene_tab <- vgene_usage %>% filter(gene %in% vgene_top) %>%
  mutate(gene = factor(gene, levels = vgene_top)) %>% order_tissue() %>% mutate(.s = "V gene usage")
# Fisher exact test over the FULL gene x tissue table (not just the top 12).
vgene_fisher <- vgene_usage %>% select(tissue, gene, n_clones) %>%
  tidyr::pivot_wider(names_from = tissue, values_from = n_clones, values_fill = 0) %>%
  tibble::column_to_rownames("gene") %>% as.matrix()
vgene_p <- tryCatch(fisher.test(vgene_fisher, workspace = 2e8)$p.value,
                    error = function(e) fisher.test(vgene_fisher, simulate.p.value = TRUE, B = 1e5)$p.value)

d_plot <- ggplot(vgene_tab, aes(x = gene, y = pct, fill = tissue)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.72) +
  annotate("text", x = Inf, y = Inf, label = p_lab(vgene_p), hjust = 1.05, vjust = 1.4, size = 2) +
  facet_wrap(~ .s) +
  scale_fill_manual(values = tissue_colors, labels = tissue_labels, name = "Tissue", na.translate = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "% of GC clones") +
  theme(legend.position = "none", strip.text = element_text(size = 8),
        panel.grid.major.x = element_blank(),
        # 12 genes in a narrow panel -> small angled tick labels.
        axis.text.x = element_text(size = 5, angle = 45, hjust = 1),
        axis.title.y = element_text(lineheight = 0.85, margin = margin(r = 1)))
save_pdf_png(d_plot, file.path(panels_dir, "f_vgene_top12"), 3.3, 1.5)

# =========================================================================
# Panel e -- example clone trees + spatial (copied from step 12)
# =========================================================================
message("Panel e: copy example clone tree PDFs")
# Step 12 writes per-clone PDFs to "<tissue>_<sample>_clone_pages/clone_<id>.pdf".
# Panel e shows the SAME representative clones as panel d: the same map section and
# the same clone, captured in repr_clone_by_sample above -- so each clone's
# tree+spatial pair in d matches its PDF in e.
e_sections <- c(thymus = map_sample_thymus, tonsil = map_sample_tonsil)
e_src <- vapply(names(e_sections), function(tissue_k) {
  samp <- e_sections[[tissue_k]]
  clone_id <- repr_clone_by_sample[[samp]]
  if (is.null(clone_id)) return(NA_character_)
  file.path(tree_spatial_dir, paste0(tissue_k, "_", samp, "_clone_pages"),
            paste0("clone_", gsub("[^A-Za-z0-9_.-]+", "_", clone_id), ".pdf"))
}, character(1))
example_clones <- tibble(
  src = unname(e_src),
  dst = c(
    file.path(panels_dir, "e_thymus_clone.pdf"),
    file.path(panels_dir, "e_tonsil_clone.pdf")
  )
)
for (i in seq_len(nrow(example_clones))) {
  if (!is.na(example_clones$src[[i]]) && file.exists(example_clones$src[[i]])) {
    file.copy(example_clones$src[[i]], example_clones$dst[[i]], overwrite = TRUE)
  } else {
    warning("Panel e source missing: ", example_clones$src[[i]])
  }
}

# =========================================================================
# Panel f -- tree shape: trunk length, mean SHM, clonal spread
# =========================================================================
message("Panel f: tree shape + clonal spread")
tree_shape <- read_csv(file.path(tree_shape_dir, "bcr_tree_shape_metrics_all_trees.csv"), show_col_types = FALSE)
# Clonal spread = MEAN within-clone normalized Euclidean distance between observed
# tips (per clone), averaged across that clone's samples. Mean (not max) so it is
# not driven by a single most-distant pair or by clone size; normalized by the
# tissue diagonal so thymus/tonsil are comparable.
clone_spread <- read_tsv(file.path(clone_stats_dir, "clone_spatial_spread.tsv"), show_col_types = FALSE) %>%
  group_by(tissue, clone_id) %>%
  summarise(clonal_spread = mean(mean_normalized, na.rm = TRUE), .groups = "drop")

# Each metric gets its own strip title AND y-axis label, so build the three as
# separate boxplots (facet_wrap gives only one shared y title) and combine them.
f_metric_labels <- c(
  trunk_length = "Norm. trunk length",
  mean_shm = "Mean SHM",
  clonal_spread = "Clonal spread"
)
f_metric_ylab <- c(
  trunk_length = "Prop. tree height",
  mean_shm = "Mut./site",
  clonal_spread = "Norm. Euclidean dist."
)
# Population: clones with >=1 sequence in a GC (clone-level GC filter). The
# "trunk_length" slot here carries the NORMALIZED trunk length (trunk / tree
# height, a proportion), matching the "Prop. tree height" axis label.
f_data <- tree_shape %>%
  filter(coalesce(n_gc_sequences, 0L) >= 1) %>%
  transmute(tissue, clone_id, trunk_length = normalized_trunk_length, mean_shm) %>%
  left_join(clone_spread, by = c("tissue", "clone_id")) %>%
  order_tissue() %>%
  pivot_longer(all_of(names(f_metric_labels)), names_to = "metric", values_to = "value") %>%
  filter(is.finite(value)) %>%
  mutate(metric = factor(f_metric_labels[metric], levels = unname(f_metric_labels)))

f_stats <- f_data %>%
  group_by(metric) %>%
  summarise(p = tryCatch(wilcox.test(value ~ tissue_label, exact = FALSE)$p.value, error = function(e) NA_real_),
            y.position = max(value, na.rm = TRUE) * 0.98, .groups = "drop") %>%
  mutate(group1 = "Thymus", group2 = "Tonsil", p.label = p_lab(p))

tree_metric_plot <- function(key) {
  lab <- f_metric_labels[[key]]
  dat <- f_data %>% filter(metric == lab)
  wt <- max(tapply(dat$value, dat$tissue_label, wtop), na.rm = TRUE)
  st <- f_stats %>% filter(metric == lab) %>% mutate(y.position = wt * 1.06)
  ggplot(dat, aes(x = tissue_label, y = value, fill = tissue)) +
    geom_boxplot(outlier.shape = NA, width = 0.65) +
    ggpubr::stat_pvalue_manual(st, label = "p.label", tip.length = 0.01, size = 2, bracket.size = 0.3) +
    facet_wrap(~ metric) +
    coord_cartesian(ylim = c(0, wt * 1.22)) +
    scale_fill_manual(values = tissue_colors, labels = tissue_labels, name = "Tissue", na.translate = FALSE) +
    labs(x = NULL, y = f_metric_ylab[[key]]) +
    theme(legend.position = "none", strip.text = element_text(size = 8)) +
    ggh4x::force_panelsizes(cols = panel_w, rows = panel_h) +
    # Normalized trunk length is a proportion (<=1): keep headroom above the box
    # via coord_cartesian, but do not draw a y-axis label above 1.0.
    (if (key == "trunk_length") scale_y_continuous(breaks = seq(0, 1, 0.25)) else NULL)
}
f_plot <- plot_grid(
  tree_metric_plot("trunk_length"),
  tree_metric_plot("mean_shm"),
  tree_metric_plot("clonal_spread"),
  ncol = 3
)
save_pdf_png(f_plot, file.path(panels_dir, "f_tree_shape"), 4.8, 1.7)

# =========================================================================
# Panel g -- join-count autocorrelation of expanded clones (two variants)
# =========================================================================
message("Panel g: join-count autocorrelation")
join_count <- read_tsv(file.path(clone_stats_dir, "clone_join_count.tsv"), show_col_types = FALSE) %>%
  filter(is.finite(statistic), variant == "all") %>%
  # Collapse a clone spanning several sections to ONE point (mean join-count z
  # across its sections), so each clone is weighted once -- matching the per-clone
  # clonal-spread panel. Otherwise a two-section clone would contribute two points.
  group_by(tissue, clone_id) %>%
  summarise(statistic = mean(statistic, na.rm = TRUE), .groups = "drop") %>%
  order_tissue() %>%
  mutate(variant = "Spatial autocorr.")

g_wt <- max(tapply(join_count$statistic, join_count$tissue_label, wtop), na.rm = TRUE)
g_wb <- min(tapply(join_count$statistic, join_count$tissue_label, wbot), na.rm = TRUE)
g_stats <- join_count %>%
  group_by(variant) %>%
  summarise(p = tryCatch(wilcox.test(statistic ~ tissue_label, exact = FALSE)$p.value, error = function(e) NA_real_),
            .groups = "drop") %>%
  mutate(group1 = "Thymus", group2 = "Tonsil", y.position = g_wt * 1.06, p.label = p_lab(p))

g_plot <- ggplot(join_count, aes(x = tissue_label, y = statistic, fill = tissue)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
  geom_boxplot(outlier.shape = NA, width = 0.65) +
  ggpubr::stat_pvalue_manual(g_stats, label = "p.label", tip.length = 0.01, size = 2, bracket.size = 0.3) +
  facet_wrap(~ variant) +
  coord_cartesian(ylim = c(min(0, g_wb), g_wt * 1.22)) +
  scale_fill_manual(values = tissue_colors, labels = tissue_labels, name = "Tissue", na.translate = FALSE) +
  labs(x = NULL, y = "Join-count z") +
  theme(legend.position = "none")
save_pdf_png(g_plot, file.path(panels_dir, "g_join_count_autocorrelation"), 3.3, 1.5)

# =========================================================================
# Panel h -- patristic vs physical distance (coloured by tissue, not sample)
# =========================================================================
message("Panel h: patristic vs physical")
spatial_tip_pairs <- read_csv(file.path(patristic_dir, "within_clone_spatial_tip_pairs.csv"), show_col_types = FALSE) %>%
  filter(is.finite(patristic_distance), is.finite(physical_distance_normalized)) %>%
  order_tissue()

h_labels <- spatial_tip_pairs %>%
  group_by(tissue_label) %>%
  summarise(
    r2 = summary(lm(patristic_distance ~ physical_distance_normalized))$r.squared,
    distance_p = coef(summary(lm(patristic_distance ~ physical_distance_normalized)))["physical_distance_normalized", "Pr(>|t|)"],
    .groups = "drop"
  ) %>%
  mutate(
    r2_label = paste0("R^2 == ", signif(r2, 3)),
    p_label = p_lab(distance_p)
  )

h_plot <- ggplot(spatial_tip_pairs, aes(x = physical_distance_normalized, y = patristic_distance, color = tissue)) +
  geom_point(alpha = 0.15, size = 0.45) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.55) +
  geom_text(data = h_labels, aes(x = Inf, y = Inf, label = r2_label), inherit.aes = FALSE,
            hjust = 1.05, vjust = 1.3, size = 2, parse = TRUE) +
  geom_text(data = h_labels, aes(x = Inf, y = Inf, label = p_label), inherit.aes = FALSE,
            hjust = 1.05, vjust = 2.4, size = 2, parse = FALSE) +
  facet_wrap(~ tissue_label, nrow = 1) +
  scale_color_manual(values = tissue_colors, labels = tissue_labels, name = "Tissue", guide = "none") +
  labs(x = "Normalized Euclidean distance", y = "Patristic distance") +
  theme(legend.position = "none")
save_pdf_png(h_plot, file.path(panels_dir, "h_patristic_vs_physical"), 3.3, 1.5)

# =========================================================================
# Panel i -- same- vs different-GC patristic distance
# =========================================================================
message("Panel i: within vs between GC patristic (per pair; mixed-model p)")
# Every tip pair is shown (no information discarded). Significance is a per-tissue
# mixed model patristic ~ gc + (1|clone) computed in step 10, which makes the clone
# the unit of non-independence and avoids per-pair pseudoreplication.
gc_pair <- spatial_tip_pairs %>%
  filter(gc_comparison %in% c("same_gc", "different_gc")) %>%
  mutate(gc_status = factor(recode(gc_comparison, same_gc = "Within GC", different_gc = "Between GCs"),
                            levels = c("Within GC", "Between GCs")))

# Scale the y-axis to the boxplot whiskers (not the outlier-driven max) so there
# is no excess headroom above the boxes.
i_wt <- max(tapply(gc_pair$patristic_distance, interaction(gc_pair$tissue_label, gc_pair$gc_status, drop = TRUE), wtop), na.rm = TRUE)
i_mixed <- read_tsv(file.path(patristic_dir, "within_between_gc_mixed_test.tsv"), show_col_types = FALSE) %>%
  transmute(tissue_label = factor(tissue_labels[tissue], levels = c("Thymus", "Tonsil")), p = p_value)
i_stats <- tibble(tissue_label = factor(c("Thymus", "Tonsil"), levels = c("Thymus", "Tonsil"))) %>%
  left_join(i_mixed, by = "tissue_label") %>%
  mutate(group1 = "Within GC", group2 = "Between GCs", y.position = i_wt * 1.08, p.label = p_lab(p))
i_plot <- ggplot(gc_pair, aes(x = gc_status, y = patristic_distance, fill = tissue)) +
  geom_boxplot(outlier.shape = NA, width = 0.7) +
  ggpubr::stat_pvalue_manual(i_stats, label = "p.label", tip.length = 0.005, size = 2, bracket.size = 0.3) +
  facet_wrap(~ tissue_label, ncol = 1) +
  coord_cartesian(ylim = c(0, i_wt * 1.35)) +
  scale_fill_manual(values = tissue_colors, labels = tissue_labels, name = "Tissue", na.translate = FALSE) +
  labs(x = NULL, y = "Within clone tip pairwise patristic distance") +
  theme(legend.position = "none", axis.text.x = element_text(angle = 20, hjust = 1))
save_pdf_png(i_plot, file.path(panels_dir, "i_patristic_same_vs_diff_gc"), 3.3, 1.5)

# =========================================================================
# Panel j -- expanded-clone GC membership proportions
# =========================================================================
message("Panel j: GC membership proportions")
membership <- read_tsv(file.path(multi_gc_dir, "clone_gc_membership.tsv"), show_col_types = FALSE)
membership_props <- membership %>%
  mutate(category = factor(recode(category, no_gc = "No GC", single_gc = "Single GC", multi_gc = "Multi-GC"),
                           levels = c("No GC", "Single GC", "Multi-GC"))) %>%
  count(tissue, category, name = "n_clones") %>%
  group_by(tissue) %>%
  mutate(proportion = n_clones / sum(n_clones)) %>%
  ungroup() %>%
  order_tissue() %>%
  mutate(facet_lab = "Prop. expanded clones")

category_fill <- c("No GC" = "#BDBDBD", "Single GC" = "#4C72B0", "Multi-GC" = "#C44E52")

# Fisher's exact test on the tissue x GC-category contingency table (counts).
memb_mat <- membership_props %>%
  select(tissue_label, category, n_clones) %>%
  tidyr::pivot_wider(names_from = category, values_from = n_clones, values_fill = 0) %>%
  tibble::column_to_rownames("tissue_label") %>%
  as.matrix()
fisher_p <- tryCatch(fisher.test(memb_mat)$p.value, error = function(e) NA_real_)
j_stats <- data.frame(group1 = "Thymus", group2 = "Tonsil", y.position = 1.09,
                      p.label = p_lab(fisher_p))

j_plot <- ggplot(membership_props, aes(x = tissue_label, y = proportion, fill = category)) +
  geom_col(width = 0.7, color = "grey20", linewidth = 0.3) +
  ggpubr::stat_pvalue_manual(j_stats, label = "p.label", tip.length = 0.01, size = 2, bracket.size = 0.3) +
  facet_wrap(~ facet_lab) +
  scale_fill_manual(values = category_fill, name = "GC status") +
  scale_y_continuous(labels = percent_format(), breaks = c(0.25, 0.5, 0.75, 1.0)) +
  coord_cartesian(ylim = c(0, 1.2)) +
  labs(x = NULL, y = NULL) +
  theme(legend.position = "right",
        legend.title = element_text(size = 6.5),
        legend.text = element_text(size = 6),
        legend.key.size = grid::unit(0.1, "in"),
        legend.margin = margin(1, 1, 1, 1))
save_pdf_png(j_plot, file.path(panels_dir, "j_gc_membership"), 1.7, 1.5)

# =========================================================================
# Panel k -- multi-GC clones: #GCs density + GC pair distances
# =========================================================================
message("Panel k: multi-GC #GCs density + pairwise distances")
multi_clones <- membership %>%
  filter(category == "multi_gc") %>%
  order_tissue()

k1_plot <- ggplot(multi_clones, aes(x = n_gcs, fill = tissue, color = tissue)) +
  geom_density(alpha = 0.25, adjust = 1) +
  scale_fill_manual(values = tissue_colors, labels = tissue_labels, name = "Tissue") +
  scale_color_manual(values = tissue_colors, labels = tissue_labels, name = "Tissue") +
  labs(x = "Number of GCs per multi-GC clone", y = "Density") +
  theme(legend.position = "none")
save_pdf_png(k1_plot, file.path(panels_dir, "k1_multi_gc_ngcs_density"), 4.6, 4.0)

pairwise <- read_tsv(file.path(multi_gc_dir, "multi_gc_pairwise_distances.tsv"), show_col_types = FALSE) %>%
  order_tissue()
k2_p <- tryCatch(wilcox.test(dist_normalized ~ tissue_label, data = pairwise, exact = FALSE)$p.value,
                 error = function(e) NA_real_)
k2_plot <- ggplot(pairwise, aes(x = tissue_label, y = dist_normalized, fill = tissue)) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.15, size = 0.5, alpha = 0.3) +
  annotate("text", x = 1.5, y = Inf, vjust = 1.4, size = 3,
           label = paste0("P = ", format.pval(k2_p, digits = 3, eps = 1e-16))) +
  scale_fill_manual(values = tissue_colors, labels = tissue_labels, name = "Tissue", na.translate = FALSE) +
  labs(x = NULL, y = "Normalized GC-GC distance") +
  theme(legend.position = "none")
save_pdf_png(k2_plot, file.path(panels_dir, "k2_multi_gc_pair_distance"), 4.2, 4.2)

# =========================================================================
# quantitative rows -- every data panel is the SAME size (panel_w x panel_h).
#   row 3 (row_ef): e density (CDR|FWR) | f per-GC BASELINe
#   row 4 (row_gh): g = 2x2 grid [trunk, mean SHM / clonal spread, join] | h same/diff
# =========================================================================
message("Assembling quantitative rows")
fp   <- ggh4x::force_panelsizes(cols = panel_w, rows = panel_h)
fp_e <- ggh4x::force_panelsizes(cols = grid::unit(1.26, "in"), rows = panel_h)  # e ~20% wider

# Per-GC diversity (effective Shannon) and abundance (BCRs per GC), pooled per
# tissue, for the two extra g panels.
gc_div <- read_csv(file.path(gc_metrics_dir, "bcr_abundance_diversity_dominance_per_gc.csv"),
                   show_col_types = FALSE) %>%
  mutate(tissue = tolower(tissue)) %>%
  order_tissue() %>%
  filter(!is.na(tissue_label))
gc_metric_plot <- function(col, strip_title, y_lab) {
  dat <- gc_div %>% filter(is.finite(.data[[col]])) %>% mutate(.strip = strip_title)
  wt <- max(tapply(dat[[col]], dat$tissue_label, wtop), na.rm = TRUE)
  st <- dat %>%
    summarise(p = tryCatch(wilcox.test(.data[[col]] ~ tissue_label, exact = FALSE)$p.value,
                           error = function(e) NA_real_), .groups = "drop") %>%
    mutate(.strip = strip_title, group1 = "Thymus", group2 = "Tonsil",
           y.position = wt * 1.06, p.label = p_lab(p))
  ggplot(dat, aes(x = tissue_label, y = .data[[col]], fill = tissue)) +
    geom_boxplot(outlier.shape = NA, width = 0.65) +
    ggpubr::stat_pvalue_manual(st, label = "p.label", tip.length = 0.01, size = 2, bracket.size = 0.3) +
    facet_wrap(~ .strip) +
    coord_cartesian(ylim = c(0, wt * 1.22)) +
    scale_fill_manual(values = tissue_colors, labels = tissue_labels, name = "Tissue", na.translate = FALSE) +
    labs(x = NULL, y = y_lab) +
    theme(legend.position = "none", strip.text = element_text(size = 8)) +
    ggh4x::force_panelsizes(cols = panel_w, rows = panel_h)
}

# Panel g -- isotype (c_call subclass) composition of GC sequences, thymus vs
# tonsil. Reads step 18's subclass counts. Legend organised by class: IgM, IgD,
# then the IgG subclasses (1-4) and IgA subclasses (1-2) kept together, numbered.
iso_levels <- c("IgM", "IgD", "IgG1", "IgG2", "IgG3", "IgG4", "IgA1", "IgA2", "IgE")
iso_colors <- c(IgM = "#3B4CC0", IgD = "#7B9FF9",
                IgG1 = "#1B7837", IgG2 = "#5AAE61", IgG3 = "#A6DBA0", IgG4 = "#D9F0D3",
                IgA1 = "#B2182B", IgA2 = "#EF8A62", IgE = "#762A83")
iso_dat <- read_tsv(file.path(isotype_dir, "c_call_gc_stacked_bar.tsv"),
                    show_col_types = FALSE) %>%
  mutate(isotype = sub("^IGH", "Ig", cat)) %>%
  filter(isotype %in% iso_levels) %>%
  mutate(isotype  = factor(isotype, levels = iso_levels),
         tissue_f = factor(tissue,  levels = c("Thymus", "Tonsil")))
iso_present <- iso_dat %>% group_by(isotype) %>%
  summarise(t = sum(n_seq), .groups = "drop") %>% filter(t > 0) %>% pull(isotype)
iso_obs <- iso_levels[iso_levels %in% as.character(iso_present)]
iso_tab <- iso_dat %>% select(tissue, isotype, n_seq) %>%
  tidyr::pivot_wider(names_from = tissue, values_from = n_seq, values_fill = 0) %>%
  tibble::column_to_rownames("isotype") %>% as.matrix()
iso_p <- tryCatch(fisher.test(iso_tab, workspace = 2e8)$p.value,
                  error = function(e) fisher.test(iso_tab, simulate.p.value = TRUE, B = 1e5)$p.value)
# Class-level exact test (IgM/IgD/IgG/IgA) -- the statistic for the class-switching
# claim; the subclass table is too large for an exact test (falls back to MC).
iso_cls_tab <- iso_dat %>%
  mutate(cls = sub("[0-9]+$", "", as.character(isotype))) %>%
  group_by(tissue, cls) %>% summarise(n = sum(n_seq), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = tissue, values_from = n, values_fill = 0) %>%
  tibble::column_to_rownames("cls") %>% as.matrix()
iso_cls_p <- fisher.test(iso_cls_tab)$p.value
iso_dat <- iso_dat %>% mutate(.s = "Isotype")  # single facet -> grey strip title
iso_plot <- ggplot(iso_dat, aes(y = tissue_f, x = n_seq, fill = isotype)) +
  geom_col(position = "fill", width = 0.53, colour = "white", linewidth = 0.1) +
  annotate("text", x = 0.5, y = 2.55, label = p_lab(iso_cls_p), size = 2) +
  facet_wrap(~ .s) +
  scale_fill_manual(values = iso_colors, breaks = iso_obs, name = NULL, drop = FALSE) +
  scale_x_continuous(labels = scales::label_number(scale = 100), expand = expansion(mult = c(0, 0.02))) +
  scale_y_discrete(limits = rev, expand = expansion(add = c(0.45, 0.7))) +  # Thymus on top; headroom for P
  labs(x = "% of GC sequences", y = NULL) +
  guides(fill = guide_legend(ncol = 3, byrow = TRUE)) +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 6),
        legend.key.size = unit(0.08, "in"), legend.margin = margin(0, 0, 0, 0),
        legend.key.spacing.x = unit(0.02, "in"), legend.key.spacing.y = unit(0, "in"),
        legend.box.spacing = unit(0.02, "in"),
        strip.text = element_text(size = 8),
        panel.grid.major.y = element_blank(),
        axis.text.x = element_text(size = 7),
        axis.text.y = element_text(size = 7, angle = 45, hjust = 1)) +
  # Fixed panel size (width AND height), deterministic position. Shorter than the
  # 0.9" quant panels (a stacked bar needs less height); top-alignment is handled
  # in row_efg by padding e/f's bottom so their totals match g (panel + legend).
  ggh4x::force_panelsizes(cols = grid::unit(0.935, "in"), rows = grid::unit(0.6825, "in"))

# row 3: e density (CDR|FWR) | f per-GC BASELINe | g isotype composition.
# rel_widths sum to 6.5 (= sheet width) so each unit is one inch. e and f are the
# SAME size (both use fp); e's left aligns with g_grid below (0.15" inset); f sits
# 0.2" right of e; the isotype panel g fills the space to the right of f.
# Only a single leading spacer (for e's left inset, matching grid h below); the
# e-f and f-g gaps are plot margins so cowplot's align="h"/axis="t" (top-align)
# is not broken by interspersed NULL cells.
# All panels FIXED size (force_panelsizes cols+rows), so positions are deterministic.
# Build e/f/g, then MANUALLY align their three plotting boxes: force all three panels
# to the SAME panel height (rows = panel_h), then equalize each plot's above-panel
# height (top margin) and total height (bottom margin). With equal totals cowplot does
# no vertical centring offset, and with equal above-panel heights the panel TOPS (and,
# since panel heights match, bottoms) coincide. f's panel is 75% wider than the others.
.efg_m <- function(p) {
  g <- ggplot2::ggplotGrob(p)
  pr <- g$layout[grepl("^panel", g$layout$name), , drop = FALSE]  # faceted panels: panel-1-1, ...
  hs <- as.numeric(grid::convertHeight(g$heights, "in", valueOnly = TRUE))
  c(above = sum(hs[seq_len(min(pr$t) - 1L)]), total = sum(hs))
}
e_base <- c_plot + ggh4x::force_panelsizes(cols = panel_w, rows = panel_h) +
  theme(plot.margin = margin(3, 3, 7, 3))
f_base <- d_plot + ggh4x::force_panelsizes(cols = panel_w * 0.9 * 1.75, rows = panel_h) +  # f panel 75% wider
  labs(x = " ") +
  theme(plot.margin = margin(3, 3, 7, 12),
        axis.title.y = element_text(lineheight = 0.85, margin = margin(r = 0)))
g_base <- iso_plot + ggh4x::force_panelsizes(rows = panel_h) +
  theme(plot.margin = margin(3, 3, 3, 6))
.M <- vapply(list(e_base, f_base, g_base), .efg_m, numeric(2))  # rows: above,total; cols e,f,g
.PT <- 72.27
.addtop <- (max(.M["above", ]) - .M["above", ]) * .PT          # pt, equalize above-panel
.tot2 <- .M["total", ] + .addtop / .PT
.addbot <- (max(.tot2) - .tot2) * .PT                          # pt, equalize total height
e_fin <- e_base + theme(plot.margin = margin(3 + .addtop[1], 3, 7 + .addbot[1], 3))
f_fin <- f_base + theme(plot.margin = margin(3 + .addtop[2], 3, 7 + .addbot[2], 12),
                        axis.title.y = element_text(lineheight = 0.85, margin = margin(r = 0)))
g_fin <- g_base + theme(plot.margin = margin(3 + .addtop[3], 3, 3 + .addbot[3], 6))
row_efg <- plot_grid(
  e_fin, f_fin, g_fin, NULL,
  ncol = 4,
  rel_widths = c(2.5, 2.55, 1.4, 0.05),
  labels = c("e", "f", "g", ""), label_x = c(0, 0.1, 0.16, 0),  # nudge f right over its panel
  label_size = 9, label_fontface = "bold"
)

# row 4: g = 2x2 grid of the four tree/clone metrics; h = same/diff to its right.
# Tight left/right margins so the 2x2 columns sit close together.
tight <- theme(plot.margin = margin(2, 1, 2, 1))
# Panel h "Prop. multi-GCs": proportion of EXPANDED GC clones (>=1 GC-resident
# sequence and >=2 distinct spots, per section) that span multiple GCs, per tissue,
# with a Fisher exact test.
mgc_sum <- read_tsv(file.path(multi_gc_dir, "expanded_multi_gc_summary.tsv"), show_col_types = FALSE) %>%
  mutate(tissue = tolower(tissue)) %>% order_tissue() %>% mutate(.s = "Prop. multi-GCs")
mgc_pv <- data.frame(group1 = "Thymus", group2 = "Tonsil",
                     y.position = max(mgc_sum$prop_multi) * 1.08,
                     p.label = p_lab(unique(mgc_sum$fisher_p)[1]))
multi_gc_plot <- ggplot(mgc_sum, aes(x = tissue_label, y = prop_multi, fill = tissue)) +
  geom_col(width = 0.65) +
  ggpubr::stat_pvalue_manual(mgc_pv, label = "p.label", tip.length = 0.01, size = 2, bracket.size = 0.3) +
  facet_wrap(~ .s) +
  coord_cartesian(ylim = c(0, max(mgc_sum$prop_multi) * 1.22)) +
  scale_fill_manual(values = tissue_colors, labels = tissue_labels, name = "Tissue", na.translate = FALSE) +
  labs(x = NULL, y = "Prop. expanded GC\nclones in multiple GCs") +
  theme(legend.position = "none", strip.text = element_text(size = 8),
        axis.title.y = element_text(lineheight = 0.85, margin = margin(r = 1))) +
  ggh4x::force_panelsizes(cols = panel_w, rows = panel_h)
g_grid <- plot_grid(
  tree_metric_plot("clonal_spread") + tight, tree_metric_plot("mean_shm") + tight,
  multi_gc_plot + tight, g_plot + fp + tight,
  gc_metric_plot("shannon", "Diversity", "Shannon\ndiversity per GC") + tight,
  gc_metric_plot("n_bcr_sequences", "BCR abundance", "BCRs per GC") + tight,
  ncol = 3, align = "v", axis = "lr", labels = c("h", "", "", "", "", ""), label_size = 9, label_fontface = "bold"
)
# Widths sum to the sheet width (6.5") so cowplot does NOT stretch the cells:
# g_grid and h stay at their natural width (columns tight). Spacer columns set the
# left inset for g, the gap between g and h, and a small right margin.
# No left inset so the h letter (inside g_grid) aligns with d/e at the figure edge.
# i_plot: transparent plot background so it does not paint white over panel g's
# legend, which overflows down from the row above into i's blank top margin.
row_gh <- plot_grid(g_grid, NULL,
                    i_plot + fp + theme(plot.margin = margin(12, 3, 3, 3),
                                        plot.background = element_rect(fill = NA, colour = NA)),
                    NULL, ncol = 4,
                    rel_widths = c(4.55, 0.4, 1.5, 0.05),
                    labels = c("", "", "i", ""), label_size = 9, label_fontface = "bold")

message("Wrote Figure 4 panels to: ", panels_dir)

# =========================================================================
# Compose Figure 4
# =========================================================================
# a/b spatial maps are placed from their PDFs (raster).
# c pies, d trees, and every boxplot are live objects (crisp, no magick fuzz).
#   row 1: a BCR+AICDA | b distinct-BCR GC maps | c clonal dominance pies (top 6)
#   row 2: d example clone trees (tonsil | thymus), full width
#   row 3: e whole-tissue density (CDR|FWR) | f per-GC BASELINe
#   row 4: g 2x2 tree/clone metrics | h same/diff-GC patristic
message("Composing Figure 4")
LS <- 9  # panel-label size (pt)

# Force panel a AND panel b maps to the SAME exact image box, so the tonsil/thymus
# images are identical in size across the two panels (width in inches; height from
# the data aspect). A_MAP_W is the shared image width.
A_MAP_W <- 1.755  # shared image width (inches) for panel a and b maps
for (ds in names(a_plots)) a_plots[[ds]] <- fix_map_box(a_plots[[ds]], A_MAP_W, paste0("a:", ds))
for (ds in names(b_plots)) b_plots[[ds]] <- fix_map_box(b_plots[[ds]], A_MAP_W, paste0("b:", ds))

# Align each panel-c stacked bar with the panel-b spatial image above it. The bar
# has an x-axis BELOW its panel while the b image has a title ABOVE its panel, so
# naive centring floats the bar panel above the image. Instead: (1) give the bar
# the same above-panel space as b's title band (top margin), and (2) size the bar
# panel so the bar's TOTAL height equals b's total -- then cowplot centres both
# identically and the panels coincide.
.strip_in <- function(p) {
  g <- ggplot2::ggplotGrob(p)
  pr <- g$layout[g$layout$name == "panel", , drop = FALSE]
  hs <- as.numeric(grid::convertHeight(g$heights, "in"))
  list(above = sum(hs[seq_len(min(pr$t) - 1L)]),
       below = sum(hs[(max(pr$b) + 1L):length(hs)]),
       panel = sum(hs[min(pr$t):max(pr$b)]))
}
# The dominance legend sits as a row BELOW panel c, which frees the between-charts
# gap so the two bar charts can be taller. Each chart is sized to a target total
# height (the c column total is fixed, so these are the tallest that fit alongside
# the titles, x-axes and bottom legend row).
c_target <- stats::setNames(c(1.74, 1.82), c(map_sample_tonsil, map_sample_thymus))
for (ds in names(pie_objs)) {
  csh <- .strip_in(pie_objs[[ds]])
  panel_in <- c_target[[ds]] - csh$above - csh$below
  pie_objs[[ds]] <- pie_objs[[ds]] +
    ggh4x::force_panelsizes(rows = grid::unit(panel_in, "in"))
  message(sprintf("  c[%s]: above=%.2f below=%.2f target_total=%.2f -> panel=%.2f in",
                  ds, csh$above, csh$below, c_target[[ds]], panel_in))
}

# Shared AICDA/BCR legend, VERTICAL and placed to the RIGHT of the a maps.
a_legend <- cowplot::get_legend(a_plots[[map_sample_tonsil]])
a_maps_theme <- theme(legend.position = "none")

# Row positions for a/b/c. rel_heights sum to the row-1 height (3.687") so units are
# inches: top pad, tonsil plot, inter-row gap, thymus plot, bottom pad.
map_stack_rh <- c(0.05, 1.65, 0.10, 1.72, 0.167)

a_maps <- plot_grid(NULL, a_plots[[map_sample_tonsil]] + a_maps_theme, NULL,
                    a_plots[[map_sample_thymus]] + a_maps_theme, NULL,
                    ncol = 1, rel_heights = map_stack_rh)
# Maps on the left, then a 0.05" spacer, then the vertical legend.
a_stack <- plot_grid(a_maps, NULL, a_legend, ncol = 3, rel_widths = c(1.75, 0.05, 0.45))

# Panel b: same row positions as a; the Distinct-BCRs colourbar sits to the right
# of each map (inside the b column).
b_stack <- plot_grid(NULL, b_plots[[map_sample_tonsil]], NULL,
                     b_plots[[map_sample_thymus]], NULL,
                     ncol = 1, rel_heights = map_stack_rh)

# Panel c: clonal dominance bar charts (top 6), the two tissues stacked vertically
# and in line with a & b. Titles sit on TOP of each bar chart (added as ggtitle in
# the panel-c loop) so the bars fill the full c column. Top pad matches a/b (0.05)
# so panel c's titles and bar-tops line up with the titles and plot-tops of a & b.
# rows: top pad, tonsil chart, thin gap, thymus chart, bottom pad. Sums to the
# c-column height (3.687), same as map_stack_rh, so a/b column heights are kept.
c_stack <- plot_grid(NULL, pie_objs[[map_sample_tonsil]], NULL, pie_objs[[map_sample_thymus]], NULL,
                     ncol = 1, rel_heights = c(0.05, 1.74, 0.02, 1.82, 0.057))

# Panel d: example clone trees + spatial, tonsil left / thymus right, full width.
# Clone names overlaid on each pair's TREE side (left ~55% of the pair): tonsil in
# the upper-left, thymus in the upper-right, where there is empty space -- the
# trees themselves are not resized.
d_tonsil <- ggdraw(tree_plots[["tonsil"]]) +
  draw_label("Clone Tons-1", x = 0.02, y = 0.90, hjust = 0, vjust = 1, size = 7)
d_thymus <- ggdraw(tree_plots[["thymus"]]) +
  draw_label("Clone Thy2-1", x = 0.52, y = 0.97, hjust = 1, vjust = 1, size = 7)
d_row <- plot_grid(d_tonsil, d_thymus, ncol = 2)

# rel_widths sum to 6.5 (= sheet width) so each is a width in inches. a-col fits the
# 1.95" image + left-shift slack; b-col fits the 1.95" image + the colourbar; c-col
# takes the rest (pies shrink a little to make room for the larger b maps).
r1 <- plot_grid(a_stack, b_stack, c_stack, ncol = 3, rel_widths = c(2.25, 2.27, 1.98),
                labels = c("a", "b", "c"), label_size = LS, label_fontface = "bold")
r2 <- plot_grid(d_row, ncol = 1, labels = c("d"), label_size = LS, label_fontface = "bold")

grid <- plot_grid(r1, r2, row_efg, row_gh, ncol = 1, rel_heights = c(3.55, 1.5, 1.4, 2.6))

out_pdf <- file.path(new_subfigure_dir, "analysis", paste0("fig4_bcr", out_suffix, ".pdf"))
out_png <- file.path(new_subfigure_dir, "analysis", paste0("fig4_bcr", out_suffix, ".png"))
ggsave(out_pdf, grid, width = 6.5, height = 9.4, units = "in", bg = "white", device = cairo_pdf)
ggsave(out_png, grid, width = 6.5, height = 9.4, units = "in", dpi = 300, bg = "white", type = "cairo")
message("Wrote Figure 4:\n  ", out_pdf, "\n  ", out_png)
