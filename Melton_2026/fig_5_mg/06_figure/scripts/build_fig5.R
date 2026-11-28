#!/usr/bin/env Rscript

# Build Figure 5 (MG thymus <-> periphery) as a fully self-contained composite.
# Every panel is built live as a ggplot under the shared theme, so text is vector at the correct pt
# sizes (theme_bw base 8; panel letters 9 bold; titles/strips 8; axes 7; legend 7/6).
#
# Display panels (a-i):
#   a  study timeline (an empty box here; the schematic is added by hand).
#   b  clone sharing across compartments (UpSet).
#   c  representative clone Thy2-4: BCR tree + square spatial map.
#   d  spatial eGC-clone isotype: blood-connected vs thymus-exclusive GC clones.
#   e  GSEA of blood-connected vs thymus-only eGC pseudobulk (Reactome fgsea).
#   f  GC proliferation score vs number of blood-connected clones per GC.
#   g  TyCHE time-resolved MCC tree of clone Thy2-4.
#   h  estimated tree root date per clone (TyCHE).
#   i  blood-tip differentiation time per clone (TyCHE).
#
# The ggplot objects keep historical names (panel_g = isotype, panel_e = GSEA,
# panel_h = dose-response); the draw_plot_label() calls at assembly map them to
# the display letters above. (panel_f = SHM is defined but no longer shown.)

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr); library(patchwork)
  library(cowplot); library(dowser); library(shazam); library(ggpubr)
  library(scatterpie); library(ggtree)
})

# Shared colours matching Figure 3 panel b (grey -> navy sequential).
navy <- "#000080"; grey_mid <- "#737373"; grey_light <- "#BDBDBD"

source(file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_5_mg/00_shared/scripts/paths_ms.R"))
devtools::load_all(sirup_path, quiet = TRUE)

# MULTISAMPLE: all data comes from the single from-raw object.
ms_obj <- readSIRUP(mg_multisample_rds)

out_dir <- file.path(fig5ms_dir, "subfigures"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
tree_dir <- file.path(fig5ms_dir, "02_trees", "analysis")
# The featured clone (IGHV3-23 / IGHJ4, junction CVKGGFGDLSDYW) spans thymus, bulk, blood m0 AND
# blood m12, so panel c shows the 12-month persistence (blood-12 diamonds in the tree).
# It is found by its junction sequences, not by clone number, because the clone numbers
# change when the clones are rebuilt. FIG5_REP_CLONE sets the clone number directly.
rep_junctions <- c("TGTGTGAAAGGGGGCTTCGGGGACTTATCTGACTACTGG",
                   "TGTGCGAAAGGGGGTTTCGGGGAGTTATTGGACGACTGG",
                   "TGTGCGAAAGGGGGGTTCGGGGAGTTATTTGACTACTGG")
rep_clone <- Sys.getenv("FIG5_REP_CLONE", "")
# Display label for panel c (data are still selected by the numeric rep_clone).
rep_clone_label <- Sys.getenv("FIG5_REP_CLONE_LABEL", "Thy2-7")
LS <- 9  # panel-letter size (pt)

# --- Deterministic panel-box sizes (inches). Edit these to move/resize panels;
# every quantitative panel gets a fixed panel-border box via ggh4x, so boxes line
# up exactly and each element sits in a predictable spot. ------------------------
C_H      <- 1.70                 # panel c: tree & spatial map panel HEIGHT
C_TREE_W <- 2.15 * 1.20          # panel c: tree panel width (+20%)
FGH_H    <- 1.28                 # panels d (SHM) / e (isotype) box HEIGHT
SHM_W    <- 1.10 * 0.8           # panel d (SHM) box WIDTH
H_H      <- 1.90 * 0.85          # panel g (dose-response) box HEIGHT
E_H      <- 2.65 * 0.85          # panel f (GSEA) box HEIGHT
# NB: only panel-box HEIGHTS are forced (for exact equal-height alignment). Widths
# are relative (rel_widths in the row grids) so panels auto-fit the 180 mm page.

theme_set(theme_bw(base_size = 8))
theme_update(text = element_text(colour = "black"),
             axis.text = element_text(colour = "black", size = 7),
             axis.title = element_text(colour = "black", size = 7),
             legend.text = element_text(colour = "black", size = 6),
             legend.title = element_text(colour = "black", size = 7),
             plot.title = element_text(colour = "black", size = 8),
             strip.text = element_text(colour = "black", size = 8),
             plot.tag = element_text(colour = "black", size = LS, face = "bold"),
             plot.margin = margin(3, 3, 3, 3))
fig_sizes <- function(legend_pos = "none") theme(
  plot.title = element_text(colour = "black", size = 8, hjust = 0.5),
  axis.title = element_text(colour = "black", size = 7), axis.text = element_text(colour = "black", size = 7),
  legend.title = element_text(colour = "black", size = 7), legend.text = element_text(colour = "black", size = 6),
  legend.position = legend_pos, legend.key.size = grid::unit(0.11, "in"))
p_lab <- function(p) ifelse(is.na(p), "P=NA", ifelse(p < 1e-16, "P<1e-16", paste0("P=", signif(p, 2))))

# Isotype helpers (spatial c_call is allele-level -> sub-isotype resolvable;
# bulk/blood c_call is C-family only). Return NA when the call is ambiguous.
fam_of <- function(x) { toks <- regmatches(x, gregexpr("IGH[MDGAE]", x))
  vapply(toks, function(t){u<-unique(t); if(length(u)==1L) u else NA_character_}, character(1)) }
sub_of <- function(x) { toks <- regmatches(x, gregexpr("IGH[MDE]|IGH[GA][1-9]", x))
  vapply(toks, function(t){u<-unique(t); if(length(u)==1L) u else NA_character_}, character(1)) }
dom <- function(v){ v<-v[!is.na(v)]; if(length(v)) names(sort(table(v), decreasing=TRUE))[1] else NA_character_ }
pretty_iso <- function(x) ifelse(is.na(x), NA_character_, sub("^IGH", "Ig", x))

# ---------------------------------------------------------------------------
# Shared data: pooled clones, compartment labels, GC (barcode->polygon) map.
# ---------------------------------------------------------------------------
pooled <- as.data.frame(getReceptors(ms_obj, slot = "BCR")) %>%
  mutate(clone_id = as.character(clone_id), tissue_sample = as.character(tissue_sample),
         tissue_seq_id = as.character(tissue_seq_id),
         c_call = as.character(c_call), v_call = as.character(v_call)) %>%
  filter(!is.na(clone_id), nzchar(clone_id)) %>%
  mutate(compartment = case_when(
    tissue_sample %in% spatial_thymus_samples ~ "Spatial",
    tissue_sample %in% bulk_thymus_samples ~ "Bulk thymus",
    tissue_sample %in% blood_month0_samples ~ "Blood 0",
    tissue_sample %in% blood_month12_samples ~ "Blood 12", TRUE ~ NA_character_)) %>%
  filter(!is.na(compartment))
blood_clone_ids <- unique(pooled$clone_id[pooled$compartment %in% c("Blood 0", "Blood 12")])

# Per-slice single-sample sub-objects via filterSample(); compute each slice's GC
# dominance in-object (now returns bare per-sample polygon ids). These mirror the
# per-slice SIRUP objects the panels expect.
sirup_objs <- lapply(ms_spatial_samples, function(sl) {
  so <- subsetSIRUP(ms_obj, sample_id = sl)
  setAnalysis(so, "gc_clonal_dominance", spatialCloneDominance(object = so, slot = "BCR"), validate = FALSE)
})
names(sirup_objs) <- ms_spatial_samples

# barcode/tissue_seq_id -> polygon per slice (GC region membership).
gc_poly_map <- bind_rows(lapply(names(sirup_objs), function(sl) {
  obj <- sirup_objs[[sl]]
  region <- as.data.frame(getAnalysis(obj, "gc_clonal_dominance")$region_spatial_ids) %>%
    transmute(barcode = as.character(spatial_id), polygon = as.integer(polygon))
  as.data.frame(getReceptors(obj, slot = "BCR")) %>%
    transmute(tissue_seq_id = as.character(tissue_seq_id), barcode = as.character(barcode_10x)) %>%
    inner_join(region, by = "barcode") %>% mutate(slide = sl)
}))
gc_seq_ids <- unique(gc_poly_map$tissue_seq_id)
pooled$in_gc <- pooled$tissue_seq_id %in% gc_seq_ids
# eGC-connected clones: contain >=1 spatial-thymus sequence located in a GC polygon.
gc_clone_ids <- unique(pooled$clone_id[pooled$compartment == "Spatial" & pooled$in_gc])

# ===========================================================================
# Panel a -- study timeline (empty box, 2.5 x 1.25 in)
# ===========================================================================
message("Panel a: study timeline")
# The study timeline is a hand-drawn schematic. It is not part of the analysis, so this panel is an
# empty box that holds its place in the layout.
panel_a <- cowplot::ggdraw() +
  cowplot::draw_grob(grid::rectGrob(gp = grid::gpar(fill = NA, col = "black", lwd = 0.6)))

# ===========================================================================
# Panel b -- compartment clone-sharing UpSet (live, ComplexUpset)
# ===========================================================================
message("Panel b: UpSet")
comp_levels <- c("Spatial", "Bulk thymus", "Blood 0", "Blood 12")
memb <- pooled %>% distinct(clone_id, compartment) %>% mutate(v = TRUE) %>%
  pivot_wider(names_from = compartment, values_from = v, values_fill = FALSE) %>%
  select(clone_id, all_of(comp_levels)) %>%
  rename(`Spatial thymus` = Spatial)   # display label for the spatial compartment
# rev(plot_levels): ComplexUpset plots the first set at the bottom, so reversing
# gives top->bottom Spatial thymus, Bulk thymus, Blood 0, Blood 12.
plot_levels <- c("Spatial thymus", "Bulk thymus", "Blood 0", "Blood 12")
panel_b <- ComplexUpset::upset(
  as.data.frame(memb), intersect = rev(plot_levels),
  n_intersections = 15, sort_intersections_by = "cardinality",
  sort_sets = FALSE, name = "", set_sizes = FALSE,
  stripes = "white",  # drop the grey/white alternating row shading
  base_annotations = list(
    "Number of clones" = ComplexUpset::intersection_size(text = list(size = 1.89), fill = navy) +
      labs(title = "Clone sharing across compartments") +
      theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.3),
            axis.ticks.y = element_line(colour = "black", linewidth = 0.3),
            axis.ticks.length = grid::unit(1.5, "pt"),
            # negative right margin pulls the y-title right, close to the plot
            axis.title.y = element_text(margin = margin(r = -14)))),
  matrix = ComplexUpset::intersection_matrix(
    geom = geom_point(size = 1.5),
    segment = geom_segment(linewidth = 0.5, colour = navy)) +
    scale_color_manual(values = c(`TRUE` = navy, `FALSE` = "grey85"), guide = "none")
) & theme(text = element_text(colour = "black", size = 7),
          axis.text = element_text(colour = "black", size = 7),
          axis.title = element_text(colour = "black", size = 7),
          plot.title = element_text(size = 8, hjust = 0.5))

# ===========================================================================
# Panel c -- representative exported clone: tree + SQUARE spatial map
# ===========================================================================
full_trees <- readRDS(file.path(tree_dir, "full_trees.rds"))
if (!nzchar(rep_clone)) {
  n_hit <- vapply(full_trees$data, function(cl) sum(vapply(rep_junctions, function(j) sum(grepl(j, cl@data$sequence, fixed = TRUE)), numeric(1))), numeric(1))
  if (max(n_hit) == 0) stop("The featured clone was not found by its junction sequences.")
  rep_clone <- as.character(full_trees$clone_id[[which.max(n_hit)]])
}
message("Panel c: clone ", rep_clone, " tree/spatial")
trees_rep <- full_trees[as.character(full_trees$clone_id) == rep_clone, , drop = FALSE]
# Tips are coloured AND shaped by data source; the bulk thymus / blood 0 / blood 12
# colours match panel d (grey / vermillion / amber), spatial thymus is green.
dataset_shapes <- c("Spatial thymus" = 21, "Bulk thymus" = 22, "Blood 0" = 24, "Blood 12" = 23)
source_pal     <- c("Spatial thymus" = "#2CA02C", "Bulk thymus" = grey_mid,
                    "Blood 0" = "#D55E00", "Blood 12" = "#E69F00")
for (i in seq_along(trees_rep$data)) {
  trees_rep$data[[i]]@data <- trees_rep$data[[i]]@data %>%
    mutate(dataset = recode(source_group, spatial_thymus = "Spatial thymus", bulk_thymus = "Bulk thymus",
                            blood_month0 = "Blood 0", blood_month12 = "Blood 12"),
           dataset = factor(dataset, levels = names(dataset_shapes)))
}
present_ds <- unique(as.character(bind_rows(lapply(trees_rep$data, function(x) x@data))$dataset))
present_ds <- names(dataset_shapes)[names(dataset_shapes) %in% present_ds]
shape_vals <- dataset_shapes[present_ds]
rep_slide <- "mg_thymus_slice2"  # clone has most spatial tips in slice 2
# Pass the FULL multisample object: a single-sample object returns no pairs here
# (tips span bulk/blood samples). Keys come back as "<clone>::<sample>...".
# polygons = TRUE draws only the featured slice's polygons (SIRUP's overlay is
# sample-aware), so a single-slice clone does not pull in the other slice's GCs.
pairs <- plotSpatialCloneTreePairs(trees = trees_rep, object = ms_obj, slot = "BCR",
  clone_val = rep_clone, polygons = TRUE, polygon_fill = "white", polygon_color = "white", id = "sequence_id", sequence_id = "tissue_seq_id",
  clone = "clone_id", title = FALSE, color_by = "dataset", palette = source_pal[present_ds],
  shape_by = "dataset", shape_values = shape_vals, image_scale = fig5_image_scale,
  swap_coords = fig5_swap_coords, tree_tip_size = 2.2, spatial_tip_size = 2.0,
  tree_linewidth = 0.38, tip_stroke = 0.45, treescale_fontsize = 7 / ggplot2::.pt,
  zoom = FALSE, show_spatial_legend = TRUE, nproc = 1)
ntip_rep <- length(trees_rep$trees[[1]]$tip.label)
# The multisample tree-pairs return flattens to "<clone>::<sample>..." keys when
# the tips span multiple samples; pick the rep clone's entry for rep_slide.
rep_pair <- pairs[[rep_clone]]
if (is.null(rep_pair)) {
  cand <- grep(paste0("^", rep_clone, "::", rep_slide), names(pairs), value = TRUE)
  rep_pair <- if (length(cand)) pairs[[cand[[1]]]] else NULL
}
if (is.null(rep_pair)) stop("No tree-pair for clone ", rep_clone, "; keys: ", paste(names(pairs), collapse = ", "))
pa_tree <- rep_pair$tree
# Drop the built-in scale bar (last two layers) and re-add it in the empty
# top-left corner where it does not overlap a tip.
n_layers <- length(pa_tree$layers)
if (n_layers >= 2) pa_tree$layers <- pa_tree$layers[seq_len(n_layers - 2)]
pa_tree <- pa_tree +
  # y in tip-index units; panel is C_H inches tall over ntip_rep tips, so +0.15 in
  # up == +0.15 * ntip_rep / C_H tips.
  ggtree::geom_treescale(x = 0, y = ntip_rep * 0.9 + 0.15 * ntip_rep / C_H,
                         width = 0.01, fontsize = 7 / ggplot2::.pt) +
  # Combined shape + colour key: each source shown as its shape in its own colour.
  guides(colour = "none", fill = "none",
         shape = guide_legend(title = "Data source", nrow = 1,
                              override.aes = list(fill = unname(source_pal[present_ds]), size = 2.2))) +
  theme(legend.position = "bottom", legend.box = "vertical",
        legend.spacing.y = grid::unit(-3, "pt"), legend.box.spacing = grid::unit(1, "pt"),
        legend.margin = margin(0, 0, 0, 0),
        legend.title = element_text(size = 7), legend.text = element_text(size = 6))
pa_spat <- rep_pair$spatial +
  guides(colour = "none", fill = "none", shape = "none") +
  theme(legend.position = "none", axis.title = element_blank(), axis.text = element_blank(),
        axis.ticks = element_blank(), panel.grid = element_blank(), panel.border = element_blank(),
        # Match d's slices (theme_void): drop the panel/plot border + background so
        # no alignment box shows around the square map.
        panel.background = element_blank(), plot.background = element_blank())
# Use the spatial map exactly as plotSpatialCloneTreePairs returns it: it is
# already cropped to the tissue (no Visium fiducial frame). Do NOT override the
# coord (that is what pulled the fiducial frame into view). Just read its natural
# aspect so we can force it to the tree height while preserving that aspect.
.sp_pp  <- ggplot2::ggplot_build(pa_spat)$layout$panel_params[[1]]
.sp_asp <- diff(.sp_pp$x.range) / diff(.sp_pp$y.range)
# Build with cowplot: extract the tree legend, force tree + spatial to the same
# height (spatial square), and centre the "Clone <id>" title over the WHOLE panel.
legend_c <- cowplot::get_legend(pa_tree)
# Left margin ~0.15 in shifts all of c to the right (the earlier negative margin
# was clipping the tree). Spatial gets the same left inset so c moves as a unit.
tree_only <- pa_tree + theme(legend.position = "none", plot.margin = margin(3, 3, 3, 4)) +
  ggh4x::force_panelsizes(rows = grid::unit(C_H, "in"), cols = grid::unit(C_TREE_W, "in"))
spat_only <- pa_spat + theme(plot.margin = margin(3, 3, 3, 11)) +
  ggh4x::force_panelsizes(rows = grid::unit(C_H, "in"), cols = grid::unit(C_H * .sp_asp, "in"))
c_row <- cowplot::plot_grid(tree_only, spat_only, ncol = 2, align = "h", axis = "tb",
                            rel_widths = c(C_TREE_W, C_H * .sp_asp))
# Shrinking the c_row cell rel-height by ~0.2 (C_H -> C_H - 0.2) slides the legend
# cell up ~0.2 in so the legend follows the tree/spatial. Title + letter stay.
panel_c <- cowplot::plot_grid(
  cowplot::ggdraw() + cowplot::draw_label(paste("Clone", rep_clone_label), size = 8, y = 0.35, vjust = 1),
  c_row,
  # legend wrapped in its own plot_grid so plot.margin applies; -37 pt (~0.05 in lower than -44)
  cowplot::plot_grid(legend_c) + theme(plot.margin = margin(-37, 0, 0, 0)),
  ncol = 1, rel_heights = c(0.20, C_H - 0.2, 0.42)) +
  # all of c (title, tree, spatial, legend) up ~0.2 in
  theme(plot.margin = margin(-14.4, 0, 0, 0))

# ===========================================================================
# Panel e (display f) -- GC pseudobulk Reactome GSEA, blood-connected vs thymus-only eGCs
# ===========================================================================
message("Panel e: curated Reactome GSEA")
# Exact same curated Reactome set + labels as Fig 2 panel g; here +NES = enriched
# in blood-connected eGCs, -NES = thymus-only. Point size = -log10 FDR, fill = NES.
# Full uncurated GSEA lives in a supplement.
fg <- read.csv(file.path(fig5ms_dir, "04_gc_pseudobulk_deg", "analysis", "reactome_fgsea.csv")) %>%
  filter(is.finite(NES), !is.na(padj))
curated_paths <- c("Interferon alpha/beta signaling", "Interleukin-6 family signaling",
                   "Interleukin-4 and Interleukin-13 signaling", "Class I MHC mediated antigen processing",
                   "MHC class II antigen presentation", "Signaling by the B Cell Receptor (BCR)",
                   "Cell Cycle, Mitotic", "Translation", "Respiratory electron transport")
curated_labs <- c("Type-I IFN (IFN-α/β)", "IL-6 family signaling", "IL-4/IL-13 signaling",
                  "MHC class I antigen presn.", "MHC class II antigen presn.", "B-cell receptor signaling",
                  "Cell cycle (mitotic)", "Translation", "OXPHOS")
sel <- do.call(rbind, lapply(seq_along(curated_paths), function(i) {
  m <- fg[grepl(curated_paths[i], fg$pathway, fixed = TRUE), , drop = FALSE]
  if (!nrow(m)) return(NULL)
  m <- m[order(m$padj), ][1, ]
  data.frame(label = curated_labs[i], NES = m$NES, padj = m$padj)
}))
# Fixed top-to-bottom order matching Fig 2g. Factor levels are reversed so level 1
# sits at the bottom of the y-axis. (IL-6 is absent from the Fig-5 fgsea, so that
# slot simply drops out.)
fig2g_top2bottom <- c("IL-6 family signaling", "Type-I IFN (IFN-α/β)", "IL-4/IL-13 signaling",
                      "MHC class I antigen presn.", "MHC class II antigen presn.", "B-cell receptor signaling",
                      "Cell cycle (mitotic)", "Translation", "OXPHOS")
present_order <- intersect(fig2g_top2bottom, as.character(sel$label))
sel$label <- factor(sel$label, levels = rev(present_order))
sel$nlp <- -log10(pmax(sel$padj, .Machine$double.xmin))
panel_e <- ggplot(sel, aes(NES, label)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_segment(aes(x = 0, xend = NES, y = label, yend = label), colour = "grey75", linewidth = 0.4) +
  geom_point(aes(size = nlp, fill = NES), shape = 21, colour = "grey25", stroke = 0.3) +
  scale_fill_gradient2(low = "#0072B2", mid = "white", high = "#D55E00", midpoint = 0, name = "NES") +
  scale_size_continuous(range = c(1.2, 4.3), name = expression(-log[10] ~ FDR)) +
  guides(fill = guide_colourbar(order = 1), size = guide_legend(order = 2)) +   # NES on top, FDR below
  scale_x_continuous(expand = expansion(mult = 0.08)) +
  labs(x = "NES  (+ blood  /  − thymus-only)", y = NULL, title = "GSEA") +
  fig_sizes("right") +
  theme(panel.grid.minor = element_blank(), axis.text.y = element_text(size = 7, colour = "black"),
        plot.title = element_text(size = 8, hjust = 0.5, colour = "black"),
        legend.key.height = grid::unit(0.12, "in"), legend.key.width = grid::unit(0.08, "in"),
        legend.box.spacing = grid::unit(2, "pt")) +
  ggh4x::force_panelsizes(rows = grid::unit(E_H / 2, "in"))

# ===========================================================================
# Panel f (display d) -- SHM of eGC-connected clones across bulk thymus / blood m0 / m12
# ===========================================================================
message("Panel f: SHM of eGC-connected clones (3 compartments)")
comp_lv_f <- c("Bulk thymus", "Blood 0", "Blood 12")
comp_disp_f <- c(`Bulk thymus` = "Thymus", `Blood 0` = "Blood 0", `Blood 12` = "Blood 12")
comp_pal_f <- c(`Bulk thymus` = grey_mid, `Blood 0` = "#D55E00", `Blood 12` = "#E69F00")
shm_f <- pooled %>%
  filter(compartment %in% comp_lv_f, clone_id %in% gc_clone_ids,
         !is.na(germline_alignment), nzchar(germline_alignment)) %>%
  observedMutations(sequenceColumn = "sequence_alignment", germlineColumn = "germline_alignment",
                    frequency = TRUE, combine = TRUE, nproc = 4) %>%
  mutate(compartment = factor(compartment, levels = comp_lv_f))
n_lab_f <- shm_f %>% count(compartment)
panel_f <- ggplot(shm_f, aes(compartment, mu_freq, fill = compartment)) +
  geom_boxplot(outlier.shape = NA, linewidth = 0.3, alpha = 0.9) +
  ggpubr::stat_compare_means(comparisons = list(c(1, 2), c(2, 3), c(1, 3)), method = "wilcox.test",
                             size = 2, tip.length = 0.01, bracket.size = 0.3,
                             label.y = c(0.150, 0.165, 0.185)) +
  scale_fill_manual(values = comp_pal_f, guide = "none") +
  scale_x_discrete(labels = function(x) comp_disp_f[x]) +
  coord_cartesian(ylim = c(0, 0.20)) +
  labs(x = NULL, y = "Per-sequence SHM freq.",
       title = "Bulk BCRs clonally\nconnected to eGCs") + fig_sizes() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
  ggh4x::force_panelsizes(rows = grid::unit(FGH_H, "in"), cols = grid::unit(SHM_W, "in"))

# ===========================================================================
# Panel g (display e) -- eGC-clone spatial isotype: blood-connected vs thymus-exclusive
# ===========================================================================
message("Panel g: GC-clone spatial sub-isotype")
sub_lv <- c("IGHM","IGHD","IGHG1","IGHG2","IGHG3","IGHG4","IGHA1","IGHA2","IGHE")
sub_pal <- c(IGHM="#4C72B0",IGHD="#A6CEE3",IGHG1="#00441B",IGHG2="#1B7837",IGHG3="#5AAE61",
             IGHG4="#A6DBA0",IGHA1="#E08214",IGHA2="#FDB863",IGHE="#C44E52")
gcseq <- pooled %>% filter(compartment == "Spatial", clone_id %in% gc_clone_ids) %>%
  mutate(grp = factor(ifelse(clone_id %in% blood_clone_ids, "Blood-connected", "Thymus exclusive"),
                      levels = c("Blood-connected", "Thymus exclusive")),
         subiso = factor(sub_of(c_call), levels = sub_lv)) %>%
  filter(!is.na(subiso))
g_sub_p <- {
  tab <- table(gcseq$subiso, gcseq$grp); tab <- tab[rowSums(tab) > 0, , drop = FALSE]
  ft <- tryCatch(fisher.test(tab, workspace = 2e8), error = function(e) fisher.test(tab, simulate.p.value = TRUE, B = 1e5))
  paste0("Fisher P =\n", signif(ft$p.value, 3), if (grepl("simulated", ft$method)) " (MC)" else "")
}
g_nl <- gcseq %>% count(grp)
g_df <- gcseq %>% count(grp, subiso, .drop = FALSE) %>% group_by(grp) %>% mutate(prop = n / sum(n)) %>% ungroup()
message("ISOTYPE %: ", paste(apply(g_df[g_df$subiso %in% c("IGHG1","IGHG3","IGHM"),], 1,
        function(r) sprintf("%s %s=%.1f%%", r["grp"], r["subiso"], 100*as.numeric(r["prop"]))), collapse=" | "),
        " | ", g_sub_p)
g_xlabs <- setNames(as.character(g_nl$grp), as.character(g_nl$grp))
panel_g <- ggplot(g_df, aes(grp, prop, fill = subiso)) +
  geom_col(width = 0.7, colour = "grey30", linewidth = 0.15) +
  # p-value moved out of the subtitle to the top of the legend (above the keys).
  scale_fill_manual(values = sub_pal, name = paste0(g_sub_p, "\nIsotype"), drop = FALSE) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) + scale_x_discrete(labels = g_xlabs) +
  labs(x = NULL, y = "Prop. sequences",
       title = "Spatial eGC clones\nisotype") +
  fig_sizes("right") + theme(plot.subtitle = element_text(size = 6, hjust = 0.5),
        axis.text.x = element_text(angle = 30, hjust = 1),
        legend.key.size = grid::unit(0.07, "in"), legend.text = element_text(size = 5.5),
        legend.title = element_text(size = 6.5)) +
  ggh4x::force_panelsizes(rows = grid::unit(FGH_H, "in"), cols = grid::unit(0.95 * 0.8 * 1.20, "in"))

# ===========================================================================
# Panel h (display g) -- dose-response: GC proliferation score vs # blood-connected clones
# ===========================================================================
message("Panel h (figure g): proliferation dose-response")
dose <- read.csv(file.path(fig5ms_dir, "05_gc_programs", "analysis", "dose_response_table.csv"))
dose$slice <- factor(dose$slice, levels = c("Slice 1", "Slice 2"))
dr_ct  <- suppressWarnings(cor.test(dose$Proliferation, dose$n_blood_connected, method = "spearman"))
dr_rho <- sprintf("rho == %.2f", unname(dr_ct$estimate))
dr_p   <- sprintf("italic(P) == %.3f", dr_ct$p.value)
slice_pal <- c("Slice 1" = "#56B4E9", "Slice 2" = "#E69F00")
panel_h <- ggplot(dose, aes(Proliferation, n_blood_connected)) +
  geom_smooth(method = "lm", se = FALSE, colour = "grey65", linewidth = 0.4) +
  geom_point(aes(fill = slice, size = n_clones), shape = 21, colour = "grey25", stroke = 0.3) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.12, vjust = 1.4, size = 2.3, parse = TRUE, label = dr_rho) +
  annotate("text", x = -Inf, y = Inf, hjust = -0.12, vjust = 3.0, size = 2.3, parse = TRUE, label = dr_p) +
  scale_fill_manual(values = slice_pal, name = NULL) +
  scale_size_continuous(range = c(1.5, 5), name = "Number of\nclones in GC") +
  scale_y_continuous(breaks = 0:5, expand = expansion(mult = c(0.05, 0.12))) +
  labs(x = "GC proliferation score", y = "Blood connected clones") +
  fig_sizes("right") +
  theme(panel.grid.minor = element_blank(),
        legend.key.size = grid::unit(0.1, "in"), legend.text = element_text(size = 5.5),
        legend.title = element_text(size = 6.5), legend.spacing.y = grid::unit(2, "pt")) +
  ggh4x::force_panelsizes(rows = grid::unit(H_H * 0.85, "in"), cols = grid::unit(H_H * 1.25, "in"))

# ===========================================================================
# Panels g/h/i -- TyCHE time-resolved clonal dynamics (BEAST MCC trees).
# Reads the TyCHE output (fig_5_mg/07_tyche). Dates are in MONTHS
# relative to thymectomy (0 = thymectomy, negative = before).
# ===========================================================================
message("Panels g/h/i: TyCHE time trees")
ty_dir <- Sys.getenv("TYCHE_DIR", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_5_mg/07_tyche/analysis"))
ty_run <- "thymus_tyche_11_12_bulk_ambig_gc_fixed"
TY_MONTH   <- 365.25 / 12
MG_ONSET_M <- -0.4 * 12          # estimated MG onset, months before thymectomy
ty_mcc <- readRDS(file.path(ty_dir, paste0(ty_run, "_mcc_trees.rds")))
ty_dp  <- readRDS(file.path(ty_dir, paste0(ty_run, "_diff_points.rds")))
ty_mcc$clone_id <- as.character(ty_mcc$clone_id); ty_dp$clone_id <- as.character(ty_dp$clone_id)
ty_TIME <- "sample_time"; ty_TRAIT <- "cell_type"; ty_TISSUE <- "tissue"
ty_by_id  <- setNames(ty_mcc$data, ty_mcc$clone_id)
ty_newest <- vapply(ty_by_id, function(cl) max(as.numeric(cl@data[[ty_TIME]]), na.rm = TRUE), numeric(1))
ty_h2m    <- function(height, clone_id) (unname(ty_newest[as.character(clone_id)]) - height) / TY_MONTH
ty_nseq   <- vapply(ty_by_id, function(cl) nrow(cl@data), numeric(1))
ty_order  <- names(sort(ty_nseq, decreasing = TRUE))
ty_colors <- setNames(scales::hue_pal()(length(ty_order)), ty_order)
# Tip shapes match the panel-c tree: circle / square / triangle / diamond.
TY_TISSUE_LABELS <- c(spatial_thymus = "Spatial thymus", bulk_thymus = "Bulk thymus",
                      blood_month0 = "Blood 0", blood_month12 = "Blood 12")
TY_TREE_SHAPES <- c("Spatial thymus" = 21, "Bulk thymus" = 22, "Blood 0" = 24, "Blood 12" = 23, "Germline" = 8)
TY_DIFF_SHAPES <- c(blood_month0 = 24, blood_month12 = 23)
ty_set1    <- RColorBrewer::brewer.pal(3, "Set1")
ty_typecol <- c(GC = ty_set1[1], other = ty_set1[2], `?` = ty_set1[3])

ty_tips <- ty_mcc %>% rowwise() %>% reframe(
  clone_id = as.character(clone_id), tip = as.character(data@data$sequence_id),
  time = as.numeric(data@data[[ty_TIME]]), type = as.character(data@data[[ty_TRAIT]]),
  tissue = as.character(data@data[[ty_TISSUE]]))
ty_gp <- function(params, item, col) as.numeric(params[[col]][params$item == item][1])
ty_root <- ty_mcc %>% rowwise() %>% mutate(
  root_date = ty_h2m(ty_gp(parameters, "TreeHeight", "mean"),      clone_id),
  root_lo   = ty_h2m(ty_gp(parameters, "TreeHeight", "X95.HPDup"), clone_id),
  root_hi   = ty_h2m(ty_gp(parameters, "TreeHeight", "X95.HPDlo"), clone_id)) %>%
  select(clone_id, root_date, root_lo, root_hi)
ty_dd <- ty_dp %>% inner_join(ty_tips, by = c("clone_id", "tip")) %>%
  filter(type == "other", tissue %in% c("blood_month0", "blood_month12")) %>%
  mutate(date_mean = ty_h2m(diff_height_mean, clone_id),
         date_lo   = ty_h2m(diff_height_95HPDhi, clone_id),
         date_hi   = ty_h2m(diff_height_95HPDlo, clone_id))

ty_blk <- theme(panel.border = element_rect(colour = "black", fill = NA),
                panel.grid.minor = element_blank(), plot.title = element_text(size = 8, hjust = 0.5),
                legend.title = element_text(size = 6.5), legend.text = element_text(size = 6),
                legend.key.size = grid::unit(0.09, "in"))

# h: time-resolved MCC tree of the representative clone (branches = expected GC
# occupancy, tips = cell type x tissue). Box removed; dates in months.
# The 11/12 TyCHE rerun is built on this run's clustering and includes the featured
# clone, so panel g shows the SAME clone as panel c (Thy2-7 = rep_clone).
ty_rep_clone <- Sys.getenv("TYCHE_REP_CLONE", rep_clone)
ty_ix <- match(ty_rep_clone, ty_mcc$clone_id)
ty_tr <- ty_mcc$trees[[ty_ix]]; ty_cl <- ty_mcc$data[[ty_ix]]
ty_p <- ggtree(ty_tr, aes(color = as.numeric(expectedOccupancies)), linewidth = 0.3) +
  scale_color_gradient(low = ty_typecol[["other"]], high = ty_typecol[["GC"]],
                       limits = c(0, 1), name = "Exp. occupancy (GC)", na.value = "black")
ty_p <- ty_p %<+% transmute(ty_cl@data, label = sequence_id,
                            tissue = unname(TY_TISSUE_LABELS[as.character(.data[[ty_TISSUE]])]))
ty_germ <- ty_p$data$isTip & is.na(ty_p$data$tissue)
ty_p$data$tissue[ty_germ] <- "Germline"; ty_p$data$expectedOccupancies[ty_germ] <- NA
ty_newtips <- ty_cl@data$sequence_id[ty_cl@data[[ty_TIME]] == ty_newest[ty_rep_clone]]
ty_h1 <- max(ty_p$data$x[ty_p$data$isTip & ty_p$data$label %in% ty_newtips])
ty_p$data$x <- (ty_p$data$x - ty_h1 + ty_newest[ty_rep_clone]) / TY_MONTH
panel_tree <- ty_p +
  geom_vline(xintercept = MG_ONSET_M, linetype = 2, colour = "black", linewidth = 0.3) +
  annotate("text", x = MG_ONSET_M, y = Inf, label = "MG onset", vjust = 1.3, hjust = -0.05, size = 2, colour = "black") +
  geom_tippoint(aes(fill = !!rlang::sym(ty_TRAIT), shape = tissue), size = 1.1, stroke = 0.25, color = "black") +
  scale_shape_manual("Tissue", values = TY_TREE_SHAPES, breaks = names(TY_TREE_SHAPES)) +
  scale_fill_manual("Cell type", values = ty_typecol, na.value = "grey70") +
  guides(shape = guide_legend(override.aes = list(fill = "grey85", size = 1.4)),
         fill  = guide_legend(override.aes = list(shape = 21, size = 1.4))) +
  coord_cartesian(clip = "off") + theme_tree2() + ty_blk +
  labs(x = "Time (months)", title = paste0("Estimated clone ", rep_clone_label, " time tree")) +
  theme(legend.position = "right", panel.border = element_blank(),
        axis.text = element_text(size = 7, colour = "black"),
        axis.title = element_text(size = 7, colour = "black"),
        plot.title = element_text(size = 8, hjust = 0.5, colour = "black"))

# i: estimated tree root date per clone, with the MG-onset line.
ty_root$clone_id <- factor(ty_root$clone_id, levels = rev(ty_order))
panel_root <- ggplot(ty_root, aes(y = clone_id, x = root_date)) +
  geom_vline(xintercept = MG_ONSET_M, linetype = 2, colour = "black", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "black", linewidth = 0.3) +
  annotate("text", x = MG_ONSET_M, y = -Inf, label = "MG onset", vjust = -0.6, hjust = 1.05, size = 2, colour = "black") +
  annotate("text", x = 0, y = -Inf, label = "Thymectomy", vjust = -0.6, hjust = -0.05, size = 2, colour = "black") +
  geom_linerange(aes(xmin = root_lo, xmax = root_hi, color = clone_id), linewidth = 0.5, alpha = 0.85) +
  geom_point(aes(color = clone_id), size = 1.2) +
  scale_color_manual(values = ty_colors, guide = "none") +
  scale_y_discrete(drop = FALSE) +
  coord_cartesian(xlim = c(-8, 2)) +
  labs(y = NULL, x = "Time (months)", title = "Estimated tree root date") + ty_blk +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.title.y = element_blank(),
        plot.margin = margin(3, 8, 3, 9.8))   # left inset for "Clone" label; right inset so the 2.5 tick fits

# j: estimated differentiation time of blood tips, per clone (same y layout as i:
# clone on the y-axis, points jittered only vertically within the clone row).
ty_dd$clone_id <- factor(ty_dd$clone_id, levels = rev(ty_order))
ty_jit <- position_jitter(height = 0.2, width = 0, seed = 1)
panel_diff <- ggplot(ty_dd, aes(y = clone_id, x = date_mean)) +
  geom_vline(xintercept = MG_ONSET_M, linetype = 2, colour = "black", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "black", linewidth = 0.3) +
  annotate("text", x = MG_ONSET_M, y = -Inf, label = "MG onset", vjust = -0.6, hjust = 1.05, size = 2, colour = "black") +
  annotate("text", x = 0, y = -Inf, label = "Thymectomy", vjust = -0.6, hjust = -0.05, size = 2, colour = "black") +
  geom_linerange(aes(xmin = date_lo, xmax = date_hi, color = clone_id, group = tip), position = ty_jit, linewidth = 0.3, alpha = 0.6) +
  geom_point(aes(shape = tissue, color = clone_id, group = tip), position = ty_jit, size = 1.3, stroke = 0.4) +
  scale_shape_manual("Tissue", values = TY_DIFF_SHAPES, labels = c(blood_month0 = "Blood 0", blood_month12 = "Blood 12")) +
  scale_color_manual(values = ty_colors, guide = "none") +
  scale_y_discrete(drop = FALSE) +
  coord_cartesian(xlim = c(-8, 2)) +
  labs(y = NULL, x = "Differentiation time (months)", title = "Estimated blood-tip differentiation") + ty_blk +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.title.y = element_blank(),
        plot.margin = margin(3, 8, 3, 9.8), legend.position = "bottom")

# ===========================================================================
# Assemble
# ===========================================================================
message("Assembling")

## Row 1: a | b ------------------------------------------------------------
row_ab <- (wrap_elements(full = panel_a) | wrap_elements(full = panel_b)) +
  plot_layout(widths = c(1, 1.7)) +
  plot_annotation(tag_levels = list(c("a", "b")),
                  theme = theme(plot.tag = element_text(size = LS, face = "bold")))

## Body: fully deterministic inch-based layout.
##   LEFT  column = c (tree/spatial) over f (GSEA)
##   RIGHT column = d/e (SHM | isotype) over g (dose-response)
## Every cell height is in INCHES; the column rel_heights sum to BODY_H and the
## two top-level rows sum to the 250 mm sheet, so one rel-unit == one inch and all
## gaps are exact. Piece heights were measured with grid::convertHeight:
##   tree/spatial row 1.783, c legend 0.438, SHM|isotype 2.153, GSEA 1.629, dose 1.958.
C_ROW_H <- 1.783; LEG_H <- 0.240; DE_H <- 2.153; GSEA_H <- 1.629; DOSE_H <- 1.958
LETTER_H <- 0.13            # 9 pt panel letter glyph height
TOP_SP   <- LETTER_H + 0.10 # letters c/d/e at the top; plots 0.1 in below them
GAP_FG   <- 0.13            # gap above the f/g panel letters
BODY_H   <- 4.60            # a-g content height (minimal bottom pad)
HIJ_H    <- 1.96            # TyCHE band (g/h/i made 25% shorter)
ROWAB_H  <- 2.55            # row a/b height
TOTAL_IN <- ROWAB_H + BODY_H + HIJ_H   # full sheet; rows sum to it -> scale 1:1

# Panel d (SHM) removed; isotype kept in its spot (right) with a blank left slot.
panel_g_pos <- panel_g + theme(plot.margin = margin(3, 3, 3, 4.44))
shm_iso <- cowplot::plot_grid(NULL, panel_g_pos, ncol = 2,
                              rel_widths = c(0.5, 1.8)) +
  theme(plot.margin = margin(0, 0, 0, 7.2))

# c legend up 0.15 in; display f (GSEA = panel_e) up 0.25 in; display g (dose =
# panel_h) raised to top-align with display f (negative top margins within the cells).
legend_c_up <- cowplot::ggdraw(legend_c) + theme(plot.margin = margin(-10.8, 0, 0, 0))
panel_e_up  <- panel_e + theme(plot.margin = margin(-25.2, 3, 3, 3))
panel_h_up  <- panel_h + theme(plot.margin = margin(-34.4, 3, 3, 3))
left_h  <- c(TOP_SP, C_ROW_H, 0.10, LEG_H, GAP_FG, GSEA_H)
left_h  <- c(left_h, BODY_H - sum(left_h))
left_col <- cowplot::plot_grid(NULL, c_row, NULL, legend_c_up, NULL, panel_e_up, NULL,
                               ncol = 1, rel_heights = left_h)
right_h <- c(TOP_SP, DE_H, GAP_FG, DOSE_H)
right_h <- c(right_h, BODY_H - sum(right_h))
right_col <- cowplot::plot_grid(NULL, shm_iso, NULL, panel_h_up, NULL,
                                ncol = 1, rel_heights = right_h)
body <- cowplot::plot_grid(left_col, right_col, ncol = 2, rel_widths = c(1.45, 1.0))

# Letter / title y positions (body npc, vjust = 1 = glyph top). Distance-from-top
# in inches -> npc via BODY_H.
y_npc <- function(d_in) 1 - d_in / BODY_H
leg_bottom <- TOP_SP + C_ROW_H + 0.10 + LEG_H   # left column, below c legend
de_bottom  <- TOP_SP + DE_H                     # right column, below d/e plots
body <- cowplot::ggdraw(body) +
  cowplot::draw_label(paste("Clone", rep_clone_label), x = 0.27, y = 0.967, vjust = 1, size = 8) +
  cowplot::draw_plot_label(c("c", "d", "e", "f"),
                           x = c(0.000, 0.660, 0.000, 0.600),
                           y = c(0.967, 0.967,
                                 y_npc(de_bottom - 0.15), y_npc(de_bottom - 0.15)),
                           vjust = c(1, 1, 1, 1),
                           size = LS, fontface = "bold") +
  # Shift all of c-g up 0.25 in; c/d/e letters sit ~0.15 in lower so they rise only 0.1 in.
  theme(plot.margin = margin(-25.3, 0, 0, 0))

## Row 3: h (time tree, left half) | i over j (right half) -----------------
hij_right <- cowplot::plot_grid(panel_root, panel_diff, ncol = 1, align = "v", axis = "lr",
                                rel_heights = c(1, 1.3), labels = c("h", "i"),
                                label_size = LS, label_fontface = "bold")
# "Clone" written by hand to the left of panel i (no axis title, so i/j align).
hij_right <- cowplot::ggdraw(hij_right) +
  cowplot::draw_label("Clone", x = 0.02, y = 0.80, angle = 90, size = 7, colour = "black") +
  cowplot::draw_label("Clone", x = 0.02, y = 0.34, angle = 90, size = 7, colour = "black")
hij <- cowplot::plot_grid(panel_tree, hij_right, ncol = 2, rel_widths = c(1.15, 0.80),
                          labels = c("g", ""), label_size = LS, label_fontface = "bold") +
  theme(plot.margin = margin(-47, 0, 0, 0))   # raise the whole TyCHE band (0.65 in up)

fig <- cowplot::plot_grid(row_ab, body, hij, ncol = 1, rel_heights = c(ROWAB_H, BODY_H, HIJ_H)) +
  theme(plot.background = element_rect(fill = "white", colour = NA))

ggsave(file.path(out_dir, "fig5_mg.pdf"), fig, width = 180, height = TOTAL_IN * 25.4, units = "mm", bg = "white")
ggsave(file.path(out_dir, "fig5_mg.png"), fig, width = 180, height = TOTAL_IN * 25.4, units = "mm", dpi = 300, bg = "white")

# The layout is deterministic, so rather than rescale any panel we crop the blank
# strip below the content from the finished files: keep the full 180 mm width and
# the top, drop the bottom whitespace. Every panel stays pixel-/vector-identical.
SHEET_MM  <- TOTAL_IN * 25.4   # ggsave height above
KEEP_MM   <- 230               # crop the small bottom whitespace (content ends ~229.4 mm)
pdf_path  <- file.path(out_dir, "fig5_mg.pdf")
png_path  <- file.path(out_dir, "fig5_mg.png")
# PNG: crop from the top, keep KEEP_MM of height at 300 dpi.
{
  img  <- magick::image_read(png_path)
  info <- magick::image_info(img)
  keep_px <- round(KEEP_MM / 25.4 * 300)
  magick::image_write(
    magick::image_crop(img, sprintf("%dx%d+0+0", info$width, keep_px)), png_path)
}
# PDF (vector): fix the page to KEEP_MM tall and shift the content down by the
# trimmed amount, so the blank bottom strip falls off the page and the top +
# every panel stay untouched. (PDF y-origin is bottom-left.)
{
  pt_w   <- 180     / 25.4 * 72
  pt_keep <- KEEP_MM / 25.4 * 72
  pt_cut  <- (SHEET_MM - KEEP_MM) / 25.4 * 72
  tmp    <- file.path(out_dir, "fig5_mg_cropped.pdf")
  cmd    <- sprintf(
    paste0("gs -q -o %s -sDEVICE=pdfwrite -dFIXEDMEDIA ",
           "-dDEVICEWIDTHPOINTS=%.2f -dDEVICEHEIGHTPOINTS=%.2f ",
           "-c \"<</PageOffset [0 %.2f]>> setpagedevice\" -f %s"),
    shQuote(tmp), pt_w, pt_keep, -pt_cut, shQuote(pdf_path))
  if (system(cmd) == 0L) file.rename(tmp, pdf_path)
}
message("Wrote Figure 5 to: ", out_dir)
