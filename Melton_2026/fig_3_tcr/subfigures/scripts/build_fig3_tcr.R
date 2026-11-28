#!/usr/bin/env Rscript
# Figure 3: spatial TCR repertoires of MG thymus and tonsil.
#
# Reads : fig_4_bcr/02_build_sirup_objects/analysis/{thymus,tonsil}_multisample_sirup.rds (TCR slot)
#         fig_2_gex/01_build_objects/inputs/{thymus_region_polygons,gc_polygons}
# Writes: fig_3_tcr/subfigures/analysis/panels/*.pdf and *.png (one file per panel)

devtools::load_all(Sys.getenv("SIRUP_PATH"), quiet = TRUE)
library(Seurat)
library(scoper)
library(alakazam)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(ggdendro)
library(ggpubr)
library(ggh4x)
library(cowplot)
library(vegan)

root <- Sys.getenv("ANALYSIS_ROOT")
panel_dir <- file.path(root, "fig_3_tcr", "subfigures", "analysis", "panels")
dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)

tissue_colors <- c(thymus = "#7B3294", tonsil = "#008837")
tissue_labels <- c(thymus = "Thymus", tonsil = "Tonsil")

region_cols <- c(gc = "#E41A1C", cortex = "#377EB8", medulla = "#FF7F00", non_gc = "#999999")
region_labels <- c(gc = "GC", cortex = "cortex", medulla = "medulla", non_gc = "non-GC")

panel_w <- grid::unit(1.05, "in")
panel_h <- grid::unit(0.9, "in")

theme_set(theme_bw(base_size = 8))
theme_update(
  legend.position = "none",
  text = element_text(colour = "black"),
  axis.text = element_text(colour = "black", size = 7),
  axis.title = element_text(colour = "black", size = 7),
  legend.text = element_text(colour = "black"),
  legend.title = element_text(colour = "black"),
  plot.title = element_text(colour = "black"),
  strip.text = element_text(colour = "black", size = 8),
  plot.margin = margin(3, 3, 3, 3)
)

save_pdf_png <- function(plot, path_no_ext, width, height) {
  ggsave(paste0(path_no_ext, ".pdf"), plot, width = width, height = height, device = cairo_pdf)
  ggsave(paste0(path_no_ext, ".png"), plot, width = width, height = height, dpi = 300, type = "cairo")
}

order_tissue <- function(df) {
  df %>% mutate(tissue = factor(tissue, levels = c("thymus", "tonsil")),
                tissue_label = factor(tissue_labels[as.character(tissue)], levels = c("Thymus", "Tonsil")))
}

# Combined BCR + TCR objects built by fig_4_bcr/02_build_sirup_objects. Only the TCR slot is used here.
obj_dir <- file.path(root, "fig_4_bcr", "02_build_sirup_objects", "analysis")
thy <- readSIRUP(file.path(obj_dir, "thymus_multisample_sirup.rds"))
ton <- readSIRUP(file.path(obj_dir, "tonsil_multisample_sirup.rds"))
thy$receptors <- thy$receptors["tcr"]
ton$receptors <- ton$receptors["tcr"]

n_long_cdr3 <- c(thymus = sum(nchar(getReceptors(thy)$junction_aa) - 2 > 30),
                 tonsil = sum(nchar(getReceptors(ton)$junction_aa) - 2 > 30))

tcr_clones <- function(r, patient_id) {
  r <- r[nchar(r$junction_aa) - 2 <= 30, ]
  r$clone_id <- NULL
  r$patient <- patient_id
  identicalClones(r, method = "nt", fields = "patient", summarize_clones = FALSE, nproc = 2)
}
thy <- updateReceptors(thy, tcr_clones, patient_id = "mg_thymus")
ton <- updateReceptors(ton, tcr_clones, patient_id = "engblom_tonsil")

# Hand-drawn polygons: cortex (lobule) and medulla regions, and germinal centers.
region_polygon_dir <- file.path(root, "fig_2_gex", "01_build_objects", "inputs", "thymus_region_polygons")
gc_polygon_dir <- file.path(root, "fig_2_gex", "01_build_objects", "inputs", "gc_polygons")
poly_files <- list(
  mg_thymus_slice1 = c(lobule = "kh01/kh01_lobules_polygons.csv", lobule2 = "kh01/kh01_lobules_polygons_2.csv",
                       medulla = "kh01/kh01_medulla_polygons.csv"),
  mg_thymus_slice2 = c(lobule = "kh02/kh02_new_lobule_polygons.csv", lobule2 = "kh02/kh02_new_lobule_2_polygons.csv",
                       lobule3 = "kh02/kh02_new_lobule_3_polygons.csv", medulla = "kh02/kh02_new_medulla_polygons.csv",
                       medulla2 = "kh02/kh02_new_medulla_2_polygons.csv", medulla3 = "kh02/kh02_new_medulla_3_polygons.csv")
)

thy_polys <- bind_rows(lapply(names(poly_files), function(s) {
  regions <- bind_rows(lapply(names(poly_files[[s]]), function(nm) {
    p <- read.csv(file.path(region_polygon_dir, poly_files[[s]][[nm]]))
    p$polygon <- paste0(nm, "_", p$polygon)
    p
  }))
  gc <- read.csv(file.path(gc_polygon_dir, s, paste0(s, "_gc_polygons_vertices.csv")))
  gc$polygon <- paste0("gc_", gc$polygon)
  out <- bind_rows(regions, gc)
  out$sample <- s
  out
}))
thy <- addPolygons(thy, polygons = thy_polys)

region_of <- function(id) {
  id <- sub(".*::", "", id)
  out <- rep(NA_character_, length(id))
  out[grepl("^lobule", id)] <- "cortex"
  out[grepl("^medulla", id)] <- "medulla"
  out[grepl("^gc", id)] <- "gc"
  out
}

thy <- updateReceptors(thy, function(r) { r$region <- region_of(r$polygon_id); r })
ton <- updateReceptors(ton, function(r) { r$region <- ifelse(is.na(r$polygon_id), "non_gc", "gc"); r })

thy <- updateSpatial(thy, function(sp) { sp$region <- region_of(sp$polygon_id); sp })
ton <- updateSpatial(ton, function(sp) { sp$region <- ifelse(is.na(sp$polygon_id), "non_gc", "gc"); sp })

tcr <- rbind(
  data.frame(tissue = "thymus", getReceptors(thy)[, c("sample", "barcode_10x", "clone_id", "region", "v_call", "j_call", "junction_aa")]),
  data.frame(tissue = "tonsil", getReceptors(ton)[, c("sample", "barcode_10x", "clone_id", "region", "v_call", "j_call", "junction_aa")])
)
tcr <- tcr[!is.na(tcr$region), ]
tcr$clone_id <- paste(tcr$tissue, tcr$clone_id, sep = "_")
tcr$group <- paste(tcr$tissue, tcr$region)

spot_table <- function(obj, tissue) {
  sp <- getSpatial(obj)
  do.call(rbind, lapply(names(sp), function(s) data.frame(tissue = tissue, sample = s, region = sp[[s]]$region)))
}
spots <- rbind(spot_table(thy, "thymus"), spot_table(ton, "tonsil"))
spots <- spots[!is.na(spots$region), ]

count(tcr, tissue, region)
count(tcr, tissue, sample, region)

map_samples <- c(thymus = "mg_thymus_slice1", tonsil = "engblom_tonsil_section_12")
A_MAP_W <- 1.755
fix_map_box <- function(p, width_in, tag = "") {
  pp <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]
  asp <- diff(pp$x.range) / diff(pp$y.range)
  message(sprintf("  map box [%s]: %.2f x %.2f in (aspect %.2f)", tag, width_in, width_in / asp, asp))
  p +
    coord_cartesian(xlim = pp$x.range, ylim = pp$y.range, expand = FALSE) +
    ggh4x::force_panelsizes(cols = grid::unit(width_in, "in"), rows = grid::unit(width_in / asp, "in"))
}

a_plots <- list(); a_fill_vals <- list()
for (tis in names(map_samples)) {
  ds <- map_samples[[tis]]
  obj <- if (tis == "thymus") thy else ton
  a_plots[[tis]] <- plotReceptorsExpression(
    obj, group = "locus", gene = "CD3E", assay = "alra", layer = "data",
    colors = c(TRB = "#1E90FF"), feature_colors = c("grey85", "#F5C518"),
    receptor_size = 0.48, receptor_stroke = 0.5, receptor_alpha = 0.5,
    feature_size = 0.8, feature_alpha = 1.0,
    receptor_legend_title = "TCR", image_scale = "hires", swap_coords = FALSE,
    show_receptor_legend = TRUE, images = ds
  ) +
    ggtitle(tissue_labels[[tis]]) +
    theme(plot.title = element_text(size = 8),
          legend.title = element_text(size = 7), legend.text = element_text(size = 6),
          legend.key.width = unit(0.1, "in"), legend.key.height = unit(0.22, "in")) +
    scale_shape_manual(values = c(TRB = 21), labels = c(TRB = "sampled"), name = "TCR", drop = FALSE) +
    guides(fill = guide_colorbar(order = 1, title = "CD3E"), color = "none",
           shape = guide_legend(order = 2, override.aes = list(color = "#1E90FF", fill = NA, stroke = 0.5)))
  sp_a <- getSpatial(obj, ds); DefaultAssay(sp_a) <- "alra"
  av <- FetchData(sp_a, vars = "CD3E", layer = "data")[[1]]
  a_fill_vals[[tis]] <- av[is.finite(av) & av > 0]
}

a_flim <- range(unlist(a_fill_vals), na.rm = TRUE)
for (tis in names(a_plots)) {
  a_plots[[tis]] <- fix_map_box(
    a_plots[[tis]] +
      scale_fill_gradientn(colors = c("grey85", "#F5C518"), limits = a_flim, name = "CD3E") +
      theme(legend.position = "right", legend.direction = "vertical", legend.box = "vertical"),
    A_MAP_W, paste0("a:", tis))
}

save_pdf_png(a_plots$thymus, file.path(panel_dir, "a_thymus_cd3e_tcr"), 2.5, 2.0)
save_pdf_png(a_plots$tonsil, file.path(panel_dir, "a_tonsil_cd3e_tcr"), 2.5, 2.0)
a_plots$thymus | a_plots$tonsil

thy <- setAnalysis(thy, "polygon_type",
                   data.frame(polygon = unique(getPolygons(thy)$polygon_id)) %>%
                     mutate(type = coalesce(region_of(polygon), "gc")))
ton <- setAnalysis(ton, "polygon_type",
                   data.frame(polygon = unique(getPolygons(ton)$polygon_id), type = "gc"))

b_theme <- theme(legend.position = "right", plot.title = element_text(size = 8),
                 legend.title = element_text(size = 7), legend.text = element_text(size = 6),
                 legend.key.width = unit(0.12, "in"), legend.key.height = unit(0.12, "in"))

p_b0 <- plotSpatialPolygons(thy, fill_analysis = "polygon_type", fill_column = "type",
                            polygon_alpha = 0.4, polygon_color = "white", linewidth = 0.3,
                            label = FALSE, images = map_samples[["thymus"]])
pl <- which(sapply(p_b0$layers, function(l) inherits(l$geom, "GeomPolygon")))[1]
poly_d <- p_b0$layers[[pl]]$data

p_b_thy <- p_b0
p_b_thy$layers[[pl]] <- NULL
for (reg in c("cortex", "medulla", "gc")) {
  p_b_thy <- p_b_thy + geom_polygon(data = poly_d[poly_d$.sirup_fill_value == reg, ],
                                    aes(x = x, y = .sirup_y, group = polygon, fill = .sirup_fill_value),
                                    color = "white", linewidth = 0.3, alpha = 0.4, inherit.aes = FALSE)
}
p_b_thy <- fix_map_box(p_b_thy +
                         scale_fill_manual(values = region_cols, labels = region_labels, name = "Region") +
                         ggtitle("Thymus") + b_theme,
                       A_MAP_W, "b:thymus")

p_b_ton <- fix_map_box(
  plotSpatialPolygons(ton, fill_analysis = "polygon_type", fill_column = "type",
                      polygon_alpha = 0.4, polygon_color = "white", linewidth = 0.3,
                      label = FALSE, images = map_samples[["tonsil"]]) +
    scale_fill_manual(values = region_cols["gc"], labels = region_labels["gc"], name = "Region") +
    ggtitle("Tonsil") + b_theme,
  A_MAP_W, "b:tonsil")

save_pdf_png(p_b_thy, file.path(panel_dir, "b_thymus_regions"), 2.5, 2.0)
save_pdf_png(p_b_ton, file.path(panel_dir, "b_tonsil_regions"), 2.5, 2.0)
p_b_thy | p_b_ton

group_levels <- c("thymus medulla", "thymus cortex", "thymus gc", "tonsil gc", "tonsil non_gc")
group_labs <- c("thymus medulla" = "medulla", "thymus cortex" = "cortex", "thymus gc" = "GC",
                "tonsil gc" = "GC", "tonsil non_gc" = "non-GC")

by_section <- tcr %>%
  count(tissue, sample, region, group, name = "n_tcr") %>%
  left_join(count(spots, tissue, sample, region, name = "n_spots_total"),
            by = c("tissue", "sample", "region")) %>%
  mutate(tcr_per_spot = n_tcr / n_spots_total,
         group = factor(group, group_levels)) %>%
  order_tissue()

c_bar <- function(y, strip_title, y_lab) {
  ggplot(mutate(by_section, .strip = strip_title), aes(group, .data[[y]], fill = tissue)) +
    stat_summary(fun = mean, geom = "col", width = 0.65, colour = "grey20", linewidth = 0.3) +
    geom_point(size = 0.6, colour = "black", position = position_jitter(width = 0.12, height = 0, seed = 1)) +
    facet_wrap(~ .strip) +
    scale_fill_manual(values = tissue_colors, labels = tissue_labels, name = "Tissue") +
    scale_x_discrete(labels = group_labs) +
    labs(x = NULL, y = y_lab) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
    ggh4x::force_panelsizes(cols = panel_w * 1.4, rows = panel_h)
}

p_c <- plot_grid(c_bar("n_tcr", "Mean per section", "TCRs per section"),
                 c_bar("tcr_per_spot", "Mean per spot", "TCRs per spot"), ncol = 2)
save_pdf_png(p_c, file.path(panel_dir, "c_tcrs_by_region"), 4.4, 1.9)
p_c

usage <- bind_rows(lapply(c("all TCRs", "clones"), function(lvl) {
  d <- rename(tcr, section = sample)
  if (lvl == "clones") d <- distinct(d, section, region, clone_id, .keep_all = TRUE)
  bind_rows(
    mutate(d, gene = getGene(v_call, first = TRUE, strip_d = TRUE), segment = "TRBV"),
    mutate(d, gene = getGene(j_call, first = TRUE, strip_d = TRUE), segment = "TRBJ")
  ) %>%
    count(tissue, section, group, segment, gene) %>%
    group_by(tissue, section, group, segment) %>%
    mutate(freq = n / sum(n)) %>% ungroup() %>%
    mutate(level = lvl)
}))

usage_heatmap_clustered <- function(seg, lvl, min_freq = 0.01) {
  d <- usage %>% filter(segment == seg, level == lvl)
  keep <- d %>% group_by(gene) %>% summarise(m = max(freq)) %>% filter(m >= min_freq) %>% pull(gene)

  d <- d %>%
    filter(gene %in% keep) %>%
    mutate(section = as.character(section), group = as.character(group),
           region = sub("^(thymus|tonsil) ", "", group),
           row_id = paste(section, group, sep = " | ")) %>%
    select(tissue, region, section, group, row_id, gene, freq) %>%
    tidyr::complete(tidyr::nesting(tissue, region, section, group, row_id), gene, fill = list(freq = 0))

  mat <- d %>% select(gene, row_id, freq) %>%
    pivot_wider(names_from = row_id, values_from = freq) %>%
    tibble::column_to_rownames("gene") %>% as.matrix()

  hc_g <- hclust(dist(mat))
  hc_r <- hclust(dist(t(mat)))
  gene_order <- rownames(mat)[hc_g$order]
  row_order <- colnames(mat)[hc_r$order]
  n_genes <- length(gene_order); n_rows <- length(row_order)

  d <- d %>% mutate(gene = factor(gene, gene_order))
  ann <- d %>% distinct(row_id, tissue, region)
  y_scale <- scale_y_discrete(limits = row_order, expand = c(0, 0))

  strip <- function(var, values, labels, name) {
    ggplot(ann, aes(1, row_id, fill = .data[[var]])) +
      geom_tile() +
      scale_fill_manual(values = values, labels = labels, name = name) +
      y_scale + scale_x_continuous(expand = c(0, 0)) +
      theme_void() +
      theme(legend.position = "right", legend.title = element_text(size = 7),
            legend.text = element_text(size = 6), legend.key.size = unit(0.12, "in"))
  }

  p_heat <- ggplot(d, aes(gene, row_id, fill = freq)) +
    geom_tile() +
    scale_fill_gradient(low = "white", high = "#08306B", name = "Frequency") +
    scale_x_discrete(expand = c(0, 0)) + y_scale +
    labs(x = NULL, y = NULL) +
    theme(legend.position = "right", legend.title = element_text(size = 7),
          legend.text = element_text(size = 6), legend.key.size = unit(0.12, "in"),
          axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6),
          axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          panel.grid = element_blank())

  dend_g <- dendro_data(as.dendrogram(hc_g))
  p_dend_g <- ggplot(segment(dend_g)) +
    geom_segment(aes(x = x, y = y, xend = xend, yend = yend), linewidth = 0.3) +
    scale_x_continuous(limits = c(0.5, n_genes + 0.5), expand = c(0, 0)) +
    scale_y_continuous(expand = c(0, 0)) +
    labs(title = paste(seg, "usage,", lvl)) +
    theme_void() + theme(plot.title = element_text(size = 8))

  dend_r <- dendro_data(as.dendrogram(hc_r))
  p_dend_r <- ggplot(segment(dend_r)) +
    geom_segment(aes(x = y, y = x, xend = yend, yend = xend), linewidth = 0.3) +
    scale_x_reverse(expand = c(0, 0)) +
    scale_y_continuous(limits = c(0.5, n_rows + 0.5), expand = c(0, 0)) +
    theme_void()

  p_dend_g + p_dend_r + strip("tissue", tissue_colors, tissue_labels, "Tissue") +
    strip("region", region_cols, region_labels, "Region") + p_heat +
        plot_layout(design = "###A\nBCDE", widths = c(3, 1, 1, n_genes), heights = c(1, 3), guides = "collect") &
    theme(legend.position = "right")
  
}

p_d <- usage_heatmap_clustered("TRBV", "clones")
save_pdf_png(p_d, file.path(panel_dir, "d_usage_heatmap_clustered_v_clones"), 7.8, 3.2)
p_d

v_wide <- tcr %>%
  mutate(gene = getGene(v_call, first = TRUE, strip_d = TRUE)) %>%
  distinct(tissue, sample, region, clone_id, gene) %>%
  count(tissue, sample, region, gene) %>%
  group_by(tissue, sample, region) %>% mutate(freq = n / sum(n)) %>% ungroup() %>%
  select(-n) %>%
  pivot_wider(names_from = gene, values_from = freq, values_fill = 0)

v_perm <- function(t) {
  d <- filter(v_wide, tissue == t)
  m <- as.matrix(select(d, -tissue, -sample, -region))
  adonis2(m ~ region, data = d, method = "bray",
          permutations = permute::how(blocks = factor(d$sample), nperm = 999))
}

set.seed(1)
div_rf <- alphaDiversity(tcr, group = "group", clone = "clone_id", min_q = 0, max_q = 4, step_q = 0.1, nboot = 200)

div_df <- div_rf@diversity %>%
  mutate(group = as.character(group),
         tissue = factor(tissue_labels[sub(" .*", "", group)], c("Thymus", "Tonsil")),
         region = factor(sub("^(thymus|tonsil) ", "", group), c("cortex", "medulla", "gc", "non_gc")))

p_e <- ggplot(div_df, aes(q, d, color = region, fill = region)) +
  geom_ribbon(aes(ymin = d_lower, ymax = d_upper), alpha = 0.2, color = NA) +
  geom_line(linewidth = 0.5) +
  ggh4x::facet_wrap2(~ tissue, strip = ggh4x::strip_themed(
    background_x = ggh4x::elem_list_rect(fill = unname(tissue_colors)),
    text_x = ggh4x::elem_list_text(colour = "white"))) +
  scale_color_manual(values = region_cols, labels = region_labels, name = "Region") +
  scale_fill_manual(values = region_cols, labels = region_labels, name = "Region") +
  labs(x = "Diversity order (q)", y = expression("Hill diversity ("^q*D*")")) +
  ggh4x::force_panelsizes(cols = grid::unit(1.25, "in"), rows = grid::unit(1.05, "in")) +
  theme(legend.position = "bottom",
        legend.title = element_text(size = 7.5),
        legend.text = element_text(size = 7),
        legend.key.size = unit(0.16, "in"),
        legend.margin = margin(0, 0, 0, 0))
save_pdf_png(p_e, file.path(panel_dir, "e_diversity_by_tissue_4"), 3.8, 2.4)
p_e

markers <- c(effector = "GZMK", effector = "NKG7", effector = "CCL5",
             naive = "CCR7", naive = "SELL",
             Tfh = "CXCR5", Tfh = "PDCD1", Tfh = "ICOS", Tfh = "CXCL13",
             thymocyte = "CD1A", thymocyte = "RAG1",
             Treg = "FOXP3", Treg = "IL2RA", Treg = "CTLA4")

expanded_spot_expr <- function(obj, tissue) {
  keys <- getReceptors(obj) %>%
    add_count(clone_id, name = "clone_size") %>%
    filter(clone_size >= 2, !is.na(region)) %>%
    distinct(sample, barcode_10x)
  sp_list <- getSpatial(obj)
  bind_rows(lapply(names(sp_list), function(s) {
    o <- sp_list[[s]]
    if ("Spatial" %in% Assays(o)) DefaultAssay(o) <- "Spatial"
    bc <- if ("barcode_10x" %in% names(o[[]])) o$barcode_10x else colnames(o)
    keep <- colnames(o)[bc %in% keys$barcode_10x[keys$sample == s] & !is.na(o$region)]
    if (length(keep) == 0) return(NULL)
    genes <- intersect(unname(markers), rownames(o))
    FetchData(o, vars = c(genes, "region"), cells = keep, layer = "data") %>%
      mutate(sample = s, tissue = tissue)
  }))
}

spot_expr <- bind_rows(expanded_spot_expr(thy, "thymus"), expanded_spot_expr(ton, "tonsil"))

dot_exp <- spot_expr %>%
  pivot_longer(any_of(unname(markers)), names_to = "gene", values_to = "expr") %>%
  group_by(tissue, region, gene) %>%
  summarise(mean_expr = mean(expr, na.rm = TRUE), pct_expr = mean(expr > 0, na.rm = TRUE),
            n_spots = n(), .groups = "drop") %>%
  group_by(gene) %>% mutate(scaled = as.numeric(scale(mean_expr))) %>% ungroup() %>%
  mutate(group = factor(paste(tissue, region), rev(group_levels)),
         gene = factor(gene, unique(markers)),
         module = factor(names(markers)[match(gene, markers)], unique(names(markers)))) %>%
  order_tissue()

p_f <- ggplot(dot_exp, aes(gene, group, color = scaled, size = pct_expr)) +
  geom_point() +
  ggh4x::facet_grid2(rows = vars(tissue_label), cols = vars(module), scales = "free", space = "free",
                     strip = ggh4x::strip_themed(
                       background_y = ggh4x::elem_list_rect(fill = unname(tissue_colors), colour = NA),
                       text_y = ggh4x::elem_list_text(colour = "white", face = "bold"))) +
  scale_y_discrete(labels = group_labs) +
  scale_color_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B", name = "Scaled\nexpression") +
  scale_size(range = c(0.5, 3.5), labels = scales::percent, name = "% spots") +
  labs(x = NULL, y = NULL) +
  theme(legend.position = "right",
        legend.title = element_text(size = 7), legend.text = element_text(size = 6),
        legend.key.size = unit(0.12, "in"),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        panel.spacing = unit(0.05, "in"))

save_pdf_png(p_f, file.path(panel_dir, "f_expanded_clone_expression"), 6.2, 2.4)
p_f

p_lab <- function(p) {
  vapply(p, function(x) {
    if (is.na(x)) return("P=NA")
    if (x < 1e-16) return("P<1e-16")
    if (x >= 1e-3) paste0("P=", format(round(x, 3), trim = TRUE, drop0trailing = TRUE, scientific = FALSE))
    else paste0("P=", formatC(signif(x, 3), format = "e", digits = 2))
  }, character(1))
}
wtop <- function(x) { x <- x[is.finite(x)]; q <- stats::quantile(x, c(.25, .75)); m <- x[x <= q[[2]] + 1.5 * (q[[2]] - q[[1]])]; if (length(m)) max(m) else max(x) }
wbot <- function(x) { x <- x[is.finite(x)]; q <- stats::quantile(x, c(.25, .75)); m <- x[x >= q[[1]] - 1.5 * (q[[2]] - q[[1]])]; if (length(m)) min(m) else min(x) }
fp <- ggh4x::force_panelsizes(cols = panel_w, rows = panel_h)

set.seed(1)
objs <- list(thymus = thy, tonsil = ton)
spatial_id_col <- "barcode_10x"
min_seqs <- 2L

image_to_sample <- function(image) {
  s <- sirupSampleFromImage(image)
  ifelse(is.na(s), as.character(image), s)
}

spread_rows <- list(); jc_rows <- list(); gc_clone_rows <- list()
for (nm in names(objs)) {
  obj <- objs[[nm]]
  receptors <- getReceptors(obj) %>% filter(!is.na(clone_id), nzchar(as.character(clone_id)))
  clones_with_gc <- receptors %>% filter(region == "gc") %>% distinct(clone_id) %>% pull(clone_id) %>% as.character()
  gc_clone_rows[[nm]] <- tibble(tissue = nm, clone_id = clones_with_gc)

  spread <- spatialCloneSpread(obj, image_scale = "hires", swap_coords = FALSE, min_spatial_ids = 2L, collapse_within_spot = TRUE)
  ext <- spatialCoordinateExtents(obj, by = "sample", image_scale = "hires", swap_coords = FALSE)
  diag_by_sample <- setNames(ext$diagonal, ext$sample)
  spread_rows[[nm]] <- spread %>%
    mutate(tissue = nm, mean_normalized = mean_pairwise_distance / unname(diag_by_sample[sample])) %>%
    select(tissue, sample, clone_id, n_spatial_ids, mean_normalized)

  expanded <- receptors %>% count(sample, clone_id, name = "n_seq") %>%
    filter(n_seq >= min_seqs) %>% pull(clone_id) %>% as.character() %>% unique()
  clones_all <- intersect(expanded, clones_with_gc)
  res <- tryCatch(
    spatialCloneJoinCount(object = obj, receptors = receptors, spatial_id = spatial_id_col,
                          clone = "clone_id", clone_val = clones_all, polygon = NULL,
                          use_stored_polygons = FALSE, min_spatial_ids = 2,
                          image_scale = "hires", swap_coords = FALSE, alternative = "greater"),
    error = function(e) { message(nm, ": ", conditionMessage(e)); NULL })
  if (!is.null(res) && nrow(res$summary) > 0) {
    jc_rows[[nm]] <- res$summary %>% mutate(sample = image_to_sample(image), tissue = nm) %>% as_tibble()
  }
}
clone_spread <- bind_rows(spread_rows)
gc_clones <- bind_rows(gc_clone_rows)
join_count <- bind_rows(jc_rows) %>%
  group_by(tissue, sample, clone_id) %>%
  summarise(statistic = max(statistic, na.rm = TRUE), p_value = min(p_value, na.rm = TRUE), .groups = "drop")
spread_per_clone <- clone_spread %>%
  mutate(clone_id = as.character(clone_id)) %>%
  semi_join(gc_clones, by = c("tissue", "clone_id")) %>%
  group_by(tissue, clone_id) %>%
  summarise(value = mean(mean_normalized, na.rm = TRUE), .groups = "drop") %>%
  filter(is.finite(value)) %>% order_tissue() %>% mutate(.strip = "Clonal spread")

tissue_box <- function(dat, y_lab, zero_line = FALSE, floor_zero = TRUE) {
  wt <- max(tapply(dat$value, dat$tissue_label, wtop), na.rm = TRUE)
  wb <- min(tapply(dat$value, dat$tissue_label, wbot), na.rm = TRUE)
  st <- data.frame(.strip = dat$.strip[1], group1 = "Thymus", group2 = "Tonsil", y.position = wt * 1.06,
                   p.label = p_lab(wilcox.test(value ~ tissue_label, data = dat, exact = FALSE)$p.value))
  ggplot(dat, aes(tissue_label, value, fill = tissue)) +
    (if (zero_line) geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") else NULL) +
    geom_boxplot(outlier.shape = NA, width = 0.65) +
    stat_pvalue_manual(st, label = "p.label", tip.length = 0.01, size = 2, bracket.size = 0.3) +
    facet_wrap(~ .strip) +
    coord_cartesian(ylim = c(if (floor_zero) 0 else min(0, wb), wt * 1.22)) +
    scale_fill_manual(values = tissue_colors, labels = tissue_labels, name = "Tissue", na.translate = FALSE) +
    labs(x = NULL, y = y_lab) + fp
}

spread_plot <- tissue_box(spread_per_clone, "Norm. Euclidean dist.")
save_pdf_png(spread_plot, file.path(panel_dir, "h_clonal_spread"), 1.6, 1.5)
spread_plot

jc_sum <- join_count %>%
  group_by(tissue, clone_id) %>%
  summarise(z = mean(statistic, na.rm = TRUE), p = min(p_value, na.rm = TRUE), .groups = "drop") %>%
  mutate(clustered = p < 0.05) %>%
  order_tissue() %>%
  count(tissue, tissue_label, clustered) %>%
  group_by(tissue) %>% mutate(prop = n / sum(n), total = sum(n)) %>% ungroup()

jc_tab <- jc_sum %>% select(tissue_label, clustered, n) %>%
  pivot_wider(names_from = clustered, values_from = n, values_fill = 0) %>%
  tibble::column_to_rownames("tissue_label") %>% as.matrix()
jc_fisher <- fisher.test(jc_tab)$p.value

jc_plot <- jc_sum %>%
  filter(clustered) %>%
  mutate(.strip = "Spatially clustered") %>%
  ggplot(aes(tissue_label, prop, fill = tissue)) +
  geom_col(width = 0.65, colour = "grey20", linewidth = 0.3) +
  geom_text(aes(label = paste0(n, "/", total)), vjust = -0.4, size = 2) +
  stat_pvalue_manual(data.frame(.strip = "Spatially clustered", group1 = "Thymus", group2 = "Tonsil",
                                y.position = max(jc_sum$prop[jc_sum$clustered]) * 1.35,
                                p.label = p_lab(jc_fisher)),
                     label = "p.label", tip.length = 0.01, size = 2, bracket.size = 0.3) +
  facet_wrap(~ .strip) +
  scale_fill_manual(values = tissue_colors, labels = tissue_labels, name = "Tissue") +
  scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.2))) +
  labs(x = NULL, y = "Expanded GC clones") + fp

jc_plot
save_pdf_png(jc_plot, file.path(panel_dir, "h_spatial_clustering_fraction"), 1.6, 1.6)

navy <- "#000080"

upset_regions <- function(tis, comp_levels, title, n_intersections = 12) {
  memb <- tcr %>%
    filter(tissue == tis) %>%
    mutate(compartment = region_labels[region]) %>%
    distinct(clone_id, compartment)

  combos <- memb %>%
    group_by(clone_id) %>%
    summarise(combo = paste(comp_levels[comp_levels %in% compartment], collapse = " & "), .groups = "drop") %>%
    count(combo, name = "n") %>%
    arrange(desc(n)) %>%
    slice_head(n = n_intersections) %>%
    mutate(combo = factor(combo, combo))

  mat <- expand_grid(combo = combos$combo, set = comp_levels) %>%
    mutate(present = mapply(function(cmb, s) s %in% strsplit(as.character(cmb), " & ")[[1]], combo, set),
           set = factor(set, rev(comp_levels)))

  p_bar <- ggplot(combos, aes(combo, n)) +
    geom_col(fill = navy, width = 0.6) +
    geom_text(aes(label = n), vjust = -0.4, size = 2) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(x = NULL, y = "Number of clones", title = title) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          panel.grid = element_blank(),
          panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.3),
          axis.ticks.length = grid::unit(1.5, "pt"),
          plot.title = element_text(size = 8, hjust = 0.5))

  p_mat <- ggplot(mat, aes(combo, set)) +
    geom_line(data = filter(mat, present), aes(group = combo), colour = navy, linewidth = 0.5) +
    geom_point(aes(colour = present), size = 1.5) +
    scale_colour_manual(values = c(`TRUE` = navy, `FALSE` = "grey85"), guide = "none") +
    labs(x = NULL, y = NULL) +
    theme(axis.text.x = element_blank(), axis.ticks = element_blank(),
          panel.grid = element_blank(), panel.border = element_blank())

  p_bar / p_mat + plot_layout(heights = c(3, 0.35 * length(comp_levels) + 0.3))
}

p_up_thy <- upset_regions("thymus", c("cortex", "medulla", "GC"), "Thymus")
p_up_ton <- upset_regions("tonsil", c("GC", "non-GC"), "Tonsil")

save_pdf_png(p_up_thy, file.path(panel_dir, "i_upset_thymus_regions"), 2.4, 2.2)
save_pdf_png(p_up_ton, file.path(panel_dir, "i_upset_tonsil_regions"), 1.6, 2.2)
p_up_thy | p_up_ton

sig_genes <- list(cortex = c("PSMB11", "PRSS16", "CD1A", "CD1B", "CD1E"),
                  medulla = c("AIRE", "KRT5", "KRT14", "CCL21", "KRT15"),
                  gc = c("BCL6", "GCSAM", "RGS13", "LMO2", "MME"))
sig_labels <- c(cortex = "Cortex signature", medulla = "Medulla signature", gc = "GC signature")

s4_df <- bind_rows(lapply(names(getSpatial(thy)), function(s) {
  o <- getSpatial(thy)[[s]]
  DefaultAssay(o) <- "Spatial"
  for (nm in names(sig_genes)) {
    genes <- intersect(sig_genes[[nm]], rownames(o))
    if (length(genes) < length(sig_genes[[nm]])) message(s, " ", nm, " missing: ", paste(setdiff(sig_genes[[nm]], genes), collapse = ", "))
    o <- AddModuleScore(o, features = list(genes), name = paste0(nm, "_score"), seed = 1)
  }
  tibble(section = s, region = o$region,
         cortex = o$cortex_score1, medulla = o$medulla_score1, gc = o$gc_score1)
})) %>%
  filter(region %in% c("cortex", "medulla", "gc")) %>%
  pivot_longer(c(cortex, medulla, gc), names_to = "signature", values_to = "score") %>%
  mutate(region = factor(region, c("cortex", "medulla", "gc")),
         signature_lab = factor(sig_labels[signature], sig_labels),
         section = ifelse(section == "mg_thymus_slice1", "Thymus 1", "Thymus 2"))

s4_stats <- s4_df %>%
  group_by(section, signature, signature_lab) %>%
  summarise(p = wilcox.test(score[region == signature], score[region != signature])$p.value,
            .groups = "drop") %>%
  mutate(label = paste0(region_labels[signature], " vs. other: ", p_lab(p)))
p_s4 <- ggplot(s4_df, aes(region, score, fill = region)) +
  geom_violin(scale = "width", alpha = 0.3, colour = NA) +
  geom_boxplot(width = 0.15, outlier.shape = NA, linewidth = 0.3) +
  geom_text(data = s4_stats, aes(x = 2, y = Inf, label = label), vjust = 1.4, size = 2, inherit.aes = FALSE) +
  ggh4x::facet_grid2(signature_lab ~ section, scales = "free_y", independent = "y") +
  scale_fill_manual(values = region_cols, labels = region_labels) +
  scale_x_discrete(labels = region_labels) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.25))) +
  labs(x = NULL, y = "Module score") +
  ggh4x::force_panelsizes(cols = panel_w, rows = panel_h)

save_pdf_png(p_s4, file.path(panel_dir, "s4_thymus_region_signatures"), 3.4, 3.9)
p_s4

p_s5 <- usage_heatmap_clustered("TRBJ", "clones", min_freq = 0)
save_pdf_png(p_s5, file.path(panel_dir, "s5_usage_heatmap_clustered_j_clones"), 4.2, 3.2)
p_s5

v_clone <- tcr %>%
  mutate(gene = getGene(v_call, first = TRUE, strip_d = TRUE)) %>%
  distinct(tissue, region, clone_id, .keep_all = TRUE)

v_freq <- v_clone %>%
  count(tissue, region, gene) %>%
  group_by(tissue) %>%
  complete(region, gene, fill = list(n = 0)) %>%
  group_by(tissue, region) %>%
  mutate(freq = n / sum(n)) %>%
  ungroup()

v_pairs <- tibble(tissue = c("thymus", "thymus", "thymus", "tonsil"),
                  a = c("gc", "gc", "cortex", "gc"),
                  b = c("cortex", "medulla", "medulla", "non_gc"))

v_lim <- max(v_freq$freq) * 1.05

v_pair <- function(tis, a, b) {
  inner_join(filter(v_freq, tissue == tis, region == a) %>% select(gene, x = freq),
             filter(v_freq, tissue == tis, region == b) %>% select(gene, y = freq), by = "gene") %>%
    filter(x > 0 | y > 0)
}

v_scatter <- function(tis, a, b) {
  d <- v_pair(tis, a, b)
  r <- cor.test(d$x, d$y, method = "spearman", exact = FALSE)
  ggplot(d, aes(x, y)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey60") +
    geom_point(size = 0.8, alpha = 0.8, color = tissue_colors[[tis]]) +
    annotate("text", x = 0, y = v_lim, label = paste0("\u03c1 = ", sprintf("%.2f", r$estimate)),
             hjust = 0, vjust = 1, size = 2.2) +
    scale_x_continuous(breaks = c(0, 0.05, 0.10), limits = c(0, v_lim)) +
    scale_y_continuous(breaks = c(0, 0.05, 0.10), limits = c(0, v_lim)) +
    labs(x = paste(region_labels[[a]], "TRBV freq."), y = paste(region_labels[[b]], "TRBV freq.")) +
    ggh4x::force_panelsizes(cols = panel_h, rows = panel_h)
}

p_s6 <- plot_grid(plotlist = lapply(seq_len(nrow(v_pairs)), function(i) {
  v_scatter(v_pairs$tissue[i], v_pairs$a[i], v_pairs$b[i])
}), nrow = 1)

save_pdf_png(p_s6, file.path(panel_dir, "s6_trbv_region_correlation_spearman"), 5.6, 1.5)
p_s6

region_base <- function(obj, s) {
  ptype <- data.frame(polygon = unique(getPolygons(obj)$polygon_id))
  ptype$type <- region_of(ptype$polygon)
  ptype$type[is.na(ptype$type)] <- "gc"
  obj <- setAnalysis(obj, "polygon_type", ptype)
  plotSpatialPolygons(obj, sample_id = s, fill_analysis = "polygon_type", fill_column = "type",
                      polygon_alpha = 0.4, polygon_color = "white", label = FALSE)
}

fit_box <- function(p, width_in, height_in) {
  pp <- ggplot_build(p)$layout$panel_params[[1]]
  xr <- pp$x.range
  yr <- pp$y.range
  target <- width_in / height_in
  if (diff(xr) / diff(yr) > target) {
    yr <- mean(yr) + c(-0.5, 0.5) * diff(xr) / target
  } else {
    xr <- mean(xr) + c(-0.5, 0.5) * diff(yr) * target
  }
  p + coord_cartesian(xlim = xr, ylim = yr, expand = FALSE) +
    ggh4x::force_panelsizes(cols = unit(width_in, "in"), rows = unit(height_in, "in"))
}

supp_theme <- theme(plot.title = element_text(size = 8), legend.position = "none",
                    plot.margin = margin(4, 4, 4, 4),
                    plot.background = element_rect(fill = "white", color = NA))
supp_labels <- c(gc = "Germinal center", medulla = "Medulla", cortex = "Cortex")
region_panels <- function(obj, s, regions) {
  base <- region_base(obj, s)
  pl <- which(sapply(base$layers, function(l) inherits(l$geom, "GeomPolygon")))[1]
  poly_layer <- base$layers[[pl]]
  poly_d <- poly_layer$data
  fill_col <- grep("fill_value$", names(poly_d), value = TRUE)[1]
  he <- base
  he$layers[[pl]] <- NULL
  he <- he + scale_x_continuous(expand = expansion(mult = 0.04)) +
    scale_y_continuous(expand = expansion(mult = 0.04)) + supp_theme
  reg_plots <- lapply(regions, function(reg) {
    l <- ggproto(NULL, poly_layer, data = poly_d[poly_d[[fill_col]] == reg, ])
    l$aes_params <- modifyList(poly_layer$aes_params, list(linewidth = 0.2))
    he + l + scale_fill_manual(values = region_cols) + ggtitle(supp_labels[[reg]])
  })
  c(list(he + ggtitle("H&E")), reg_plots)
}

section_label <- function(s) {
  if (grepl("thymus", s)) paste("Thymus", sub(".*slice", "", s)) else paste("Tonsil", sub(".*section_", "", s))
}

supp_sets <- c(setNames(rep("thymus", length(getSpatial(thy))), names(getSpatial(thy))),
               setNames(rep("tonsil", length(getSpatial(ton))), names(getSpatial(ton))))
for (s in names(supp_sets)) {
  regions <- if (supp_sets[[s]] == "thymus") c("gc", "medulla", "cortex") else "gc"
  panels <- region_panels(if (supp_sets[[s]] == "thymus") thy else ton, s, regions)
  panels <- lapply(panels, fit_box, width_in = 1.6, height_in = 1.6)
  panels[[1]] <- panels[[1]] + labs(y = section_label(s)) +
    theme(axis.title.y = element_text(size = 8, angle = 90, margin = margin(r = 4)))
  p_row <- wrap_plots(panels, nrow = 1)
  ggsave(file.path(panel_dir, paste0("supp_regions_", s, ".pdf")), p_row,
         width = 1.85 * (length(regions) + 1) + 0.3, height = 2.1, device = cairo_pdf)
}

n_long_cdr3

rec_all <- bind_rows(
  getReceptors(thy) %>% as_tibble() %>% transmute(tissue = "thymus", sample, clone_id = as.character(clone_id), region, polygon_id),
  getReceptors(ton) %>% as_tibble() %>% transmute(tissue = "tonsil", sample, clone_id = as.character(clone_id), region, polygon_id)
)
count(rec_all, tissue)
count(rec_all, tissue, region)

by_section %>%
  group_by(tissue, region) %>%
  summarise(mean_tcr_per_spot = round(mean(tcr_per_spot), 2), n_sections = n(), .groups = "drop")

v_perm("thymus")
v_perm("tonsil")

v_pairs %>%
  rowwise() %>%
  mutate(rho = round(cor(v_pair(tissue, a, b)$x, v_pair(tissue, a, b)$y, method = "spearman"), 2)) %>%
  ungroup()

div_rf@n

spread_per_clone %>%
  group_by(tissue) %>%
  summarise(median_spread = round(median(value), 2), n_clones = n(), .groups = "drop")
wilcox.test(value ~ tissue, data = spread_per_clone, exact = FALSE)$p.value

jc_sum %>% filter(clustered) %>% select(tissue, k = n, n = total, prop)
jc_fisher

multi_gc <- rec_all %>%
  group_by(tissue, clone_id) %>%
  filter(n() >= 2, any(region == "gc", na.rm = TRUE)) %>%
  summarise(n_gcs = n_distinct(polygon_id[region == "gc" & !is.na(region)]), .groups = "drop") %>%
  mutate(multi = n_gcs > 1)
multi_gc %>%
  group_by(tissue) %>%
  summarise(k = sum(multi), n = n(), pct = round(100 * k / n, 1), .groups = "drop")
fisher.test(table(multi_gc$tissue, multi_gc$multi))$p.value

dot_exp %>% distinct(tissue, region, n_spots)

s4_stats
