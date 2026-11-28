#!/usr/bin/env Rscript

# Quantify BCR lineage tree shape for thymus and tonsil clones.
#
# GC membership is read from the TWO multi-sample objects (thymus, tonsil) via
# getReceptors(). Tree-shape math uses ape (SIRUP has no tree-balance method).
#
# Metric formulas:
#   trunk_length: root-to-MRCA distance for all observed tips after excluding the
#     Germline tip.
#   normalized_trunk_length: trunk_length / tree_height (max root-to-observed-tip
#     distance).
#     observed-tip tree after dropping Germline and resolving multifurcations with
#     ape::multi2di(random = FALSE).
#     dropping Germline.
# GC membership counts distinct (sample, polygon_id) per clone.

suppressPackageStartupMessages({
  library(ape)
  library(dplyr)
  library(ggplot2)
  library(readr)
  library(tidyr)
})

paths_file <- Sys.getenv("MS_FIG3_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R"))
if (!file.exists(paths_file)) paths_file <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R")
source(paths_file)
if (identical(Sys.getenv("SIRUP_INSTALLED", ""), "1")) library(SIRUP) else devtools::load_all(sirup_path, quiet = TRUE)
set.seed(74727L)  # reproducibility seed (SIRUP)

output_dir <- tree_shape_dir
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

tissue_colors <- c(thymus = "#7B3294", tonsil = "#008837")
gc_group_colors <- c(`single GC` = "#999999", `multiple GCs` = "#E69F00")

# One multi-sample SIRUP object per tissue (written by step 05).
object_paths <- c(
  thymus = file.path(shm_dir, "thymus_sirup_shm.rds"),
  tonsil = file.path(shm_dir, "tonsil_sirup_shm.rds")
)

# -------------------------------------------------------------------------
# Identify whether spatial clones appear in one GC polygon or multiple GCs.
# GC membership is counted over distinct (sample, polygon_id) across sections.
# -------------------------------------------------------------------------

clone_gc_rows <- list()
for (tissue_name in names(object_paths)) {
  obj <- readSIRUP(object_paths[[tissue_name]])
  receptors <- getReceptors(obj, slot = "bcr") %>% as.data.frame()

  if (!all(c("polygon_id", "sample") %in% names(receptors))) {
    stop("Missing polygon_id/sample in ", tissue_name)
  }

  clone_gc_rows[[tissue_name]] <- receptors %>%
    filter(!is.na(clone_id), !is.na(polygon_id), nzchar(as.character(polygon_id))) %>%
    transmute(
      sample = as.character(sample),
      sample_label = bcr_sample_label(as.character(sample)),
      tissue = tissue_name,
      clone_id = as.character(clone_id),
      polygon_id = as.character(polygon_id),
      tissue_seq_id = as.character(tissue_seq_id)
    ) %>%
    distinct()
}

clone_gc_summary <- bind_rows(clone_gc_rows) %>%
  group_by(tissue, clone_id) %>%
  summarize(
    n_gc_polygons = n_distinct(paste(sample, polygon_id, sep = "::")),
    n_gc_samples = n_distinct(sample),
    n_gc_sequences = n_distinct(tissue_seq_id),
    gc_group = case_when(
      n_gc_polygons > 1 ~ "multiple GCs",
      n_gc_polygons == 1 ~ "single GC",
      TRUE ~ NA_character_
    ),
    .groups = "drop"
  )

write_csv(clone_gc_summary, file.path(output_dir, "clone_gc_membership_summary.csv"))

# -------------------------------------------------------------------------
# Calculate tree-shape metrics for all thymus and tonsil clone trees.
# -------------------------------------------------------------------------

tree_paths <- c(
  thymus = file.path(tree_building_dir, "clones_thymus_spatial_only_igh_trees.rds"),
  tonsil = file.path(tree_building_dir, "clones_tonsil_all_sections_igh_trees.rds")
)

shm_clone_paths <- c(
  thymus = file.path(shm_dir, "clones_thymus_spatial_only_igh_with_shm.rds"),
  tonsil = file.path(shm_dir, "clones_tonsil_all_sections_igh_with_shm.rds")
)

clone_shm_rows <- list()
for (tissue_name in names(shm_clone_paths)) {
  clone_shm_rows[[tissue_name]] <- readRDS(shm_clone_paths[[tissue_name]]) %>%
    as_tibble() %>%
    filter(!is.na(clone_id), is.finite(mu_freq)) %>%
    mutate(
      tissue = tissue_name,
      clone_id = as.character(clone_id)
    ) %>%
    group_by(tissue, clone_id) %>%
    summarise(
      mean_shm = mean(mu_freq, na.rm = TRUE),
      .groups = "drop"
    )
}

clone_shm_summary <- bind_rows(clone_shm_rows)

# OUTSIDE-OBJECT: ape (drop.tip / node.depth.edgelength / getMRCA / multi2di) and
tree_metric_rows <- list()
for (tissue_name in names(tree_paths)) {
  trees <- readRDS(tree_paths[[tissue_name]])

  for (tree_index in seq_len(nrow(trees))) {
    tree <- trees$trees[[tree_index]]
    clone_data <- trees$data[[tree_index]]
    if (inherits(clone_data, "airrClone")) {
      clone_data <- as.data.frame(clone_data@data)
    } else {
      clone_data <- as.data.frame(clone_data)
    }

    observed_tips <- setdiff(tree$tip.label, "Germline")
    n_observed_tips <- length(observed_tips)

    trunk_length <- NA_real_
    tree_height <- NA_real_
    normalized_trunk_length <- NA_real_

    # Trunk / height metrics need the ancestry of at least two observed tips.
    if (n_observed_tips >= 2) {
      root_depths <- ape::node.depth.edgelength(tree)
      names(root_depths)[seq_along(tree$tip.label)] <- tree$tip.label
      tree_height <- max(root_depths[observed_tips], na.rm = TRUE)
      mrca_node <- ape::getMRCA(tree, observed_tips)
      trunk_length <- if (is.null(mrca_node) || is.na(mrca_node)) {
        0
      } else {
        root_depths[[mrca_node]]
      }
      normalized_trunk_length <- if (is.finite(tree_height) && tree_height > 0) {
        trunk_length / tree_height
      } else {
        NA_real_
      }
    }

    tree_metric_rows[[length(tree_metric_rows) + 1]] <- tibble(
      tissue = tissue_name,
      clone_id = as.character(trees$clone_id[[tree_index]]),
      n_tips = n_observed_tips,
      n_sequences = if ("collapse_count" %in% names(clone_data)) {
        sum(as.numeric(clone_data$collapse_count), na.rm = TRUE)
      } else {
        nrow(clone_data)
      },
      trunk_length = trunk_length,
      tree_height = tree_height,
      normalized_trunk_length = normalized_trunk_length
    )
  }
}

all_tree_metrics <- bind_rows(tree_metric_rows) %>%
  left_join(clone_gc_summary, by = c("tissue", "clone_id")) %>%
  left_join(clone_shm_summary, by = c("tissue", "clone_id")) %>%
  mutate(
    tissue = factor(tissue, levels = c("thymus", "tonsil")),
    gc_group = factor(gc_group, levels = c("single GC", "multiple GCs"))
  )

write_csv(all_tree_metrics, file.path(output_dir, "bcr_tree_shape_metrics_all_trees.csv"))

# -------------------------------------------------------------------------
# Add the SHM-matched thymus/tonsil pairs from the BASELINe analysis.
# -------------------------------------------------------------------------

matched_pairs <- read_tsv(
  file.path(baseline_dir, "baseline_nearest_shm_clone_pairs.tsv"),
  show_col_types = FALSE
) %>%
  filter(keep_pair) %>%
  transmute(
    selection_pair_id,
    thymus_clone_id = as.character(thymus_clone_id),
    tonsil_clone_id = as.character(tonsil_clone_id),
    thymus_mu_freq,
    tonsil_mu_freq,
    abs_mu_freq_diff,
    match_method
  )

write_csv(matched_pairs, file.path(output_dir, "bcr_tree_shape_matched_clone_pairs.csv"))

matched_long <- bind_rows(
  matched_pairs %>%
    transmute(
      selection_pair_id,
      tissue = "thymus",
      clone_id = thymus_clone_id,
      matched_mu_freq = thymus_mu_freq,
      abs_mu_freq_diff,
      match_method
    ),
  matched_pairs %>%
    transmute(
      selection_pair_id,
      tissue = "tonsil",
      clone_id = tonsil_clone_id,
      matched_mu_freq = tonsil_mu_freq,
      abs_mu_freq_diff,
      match_method
    )
) %>%
  mutate(tissue = factor(tissue, levels = c("thymus", "tonsil"))) %>%
  left_join(all_tree_metrics, by = c("tissue", "clone_id"))

write_csv(matched_long, file.path(output_dir, "bcr_tree_shape_metrics_shm_matched_long.csv"))

# -------------------------------------------------------------------------
# Plot
# -------------------------------------------------------------------------

metric_labels <- c(
  trunk_length = "Trunk length",
  normalized_trunk_length = "Normalized trunk length",
  mean_shm = "Mean SHM"
)
metric_names <- names(metric_labels)

metric_label_levels <- c(
  "Trunk length",
  "Normalized trunk length",
  "Mean SHM"
)

# Shared long-format recipe for both the all-clone and SHM-matched tables.
make_long <- function(df) {
  df %>%
    pivot_longer(all_of(metric_names), names_to = "metric", values_to = "value") %>%
    filter(is.finite(value)) %>%
    mutate(
      plot_value = value,
      metric = factor(metric, levels = metric_names, labels = metric_label_levels)
    )
}

all_long <- make_long(all_tree_metrics)
matched_plot_long <- make_long(matched_long)

theme_set(theme_bw(base_size = 11))

# Shared boxplot recipe. The three panels below are the same 15-line ggplot
# apart from the x/fill variable, palette, faceting, point geom, and labels.
shape_boxplot <- function(df, xvar, fill_palette, facet, facet_ncol, p_labels,
                          point_layer, fill_lab, title, rotate_x = FALSE) {
  p <- ggplot(df, aes(x = .data[[xvar]], y = plot_value, fill = .data[[xvar]])) +
    geom_boxplot(outlier.shape = NA, width = 0.65) +
    point_layer +
    geom_text(
      data = p_labels,
      aes(x = x, y = y, label = label),
      inherit.aes = FALSE,
      vjust = 1.4,
      size = 3
    ) +
    facet_wrap(facet, scales = "free_y", ncol = facet_ncol) +
    scale_fill_manual(values = fill_palette, na.translate = FALSE) +
    labs(x = NULL, y = NULL, fill = fill_lab, title = title) +
    theme(legend.position = "bottom")
  if (rotate_x) {
    p <- p + theme(axis.text.x = element_text(angle = 25, hjust = 1))
  }
  p
}

# Compute each Wilcoxon test once. The CSV summaries below are the single source
# of truth; the on-plot "P = ..." labels are derived from the same tables.
# OUTSIDE-OBJECT: wilcox.test -- base-R statistical test, no SIRUP method.
tissue_tests_all <- all_long %>%
  group_by(metric) %>%
  summarize(
    n_thymus = sum(tissue == "thymus"),
    n_tonsil = sum(tissue == "tonsil"),
    p_value = tryCatch(
      wilcox.test(value ~ tissue, exact = FALSE)$p.value,
      error = function(e) NA_real_
    ),
    .groups = "drop"
  )
write_csv(tissue_tests_all, file.path(output_dir, "bcr_tree_shape_all_trees_tissue_wilcox_tests.csv"))

tissue_p_labels <- tissue_tests_all %>%
  mutate(x = 1.5, y = Inf, label = paste0("P = ", format.pval(p_value, digits = 2, eps = 1e-16)))

matched_tests <- matched_plot_long %>%
  select(selection_pair_id, tissue, metric, value) %>%
  pivot_wider(names_from = tissue, values_from = value) %>%
  group_by(metric) %>%
  summarize(
    n_pairs = sum(is.finite(thymus) & is.finite(tonsil)),
    p_value = tryCatch(
      wilcox.test(thymus, tonsil, paired = TRUE, exact = FALSE)$p.value,
      error = function(e) NA_real_
    ),
    median_paired_difference_thymus_minus_tonsil = median(thymus - tonsil, na.rm = TRUE),
    .groups = "drop"
  )
write_csv(matched_tests, file.path(output_dir, "bcr_tree_shape_shm_matched_paired_wilcox_tests.csv"))

# Only metrics with at least one finite thymus/tonsil pair get an on-plot label.
matched_p_labels <- matched_tests %>%
  filter(n_pairs > 0) %>%
  mutate(x = 1.5, y = Inf, label = paste0("P = ", format.pval(p_value, digits = 2, eps = 1e-16)))

gc_plot_data <- all_long %>% filter(!is.na(gc_group))
gc_tests <- gc_plot_data %>%
  group_by(tissue, metric) %>%
  summarize(
    n_single_gc = sum(gc_group == "single GC"),
    n_multiple_gc = sum(gc_group == "multiple GCs"),
    p_value = tryCatch(
      wilcox.test(value ~ gc_group, exact = FALSE)$p.value,
      error = function(e) NA_real_
    ),
    .groups = "drop"
  )
write_csv(gc_tests, file.path(output_dir, "bcr_tree_shape_single_vs_multi_gc_wilcox_tests.csv"))

gc_p_labels <- gc_tests %>%
  mutate(x = 1.5, y = Inf, label = paste0("P = ", format.pval(p_value, digits = 2, eps = 1e-16)))

all_tissue_plot <- shape_boxplot(
  all_long,
  xvar = "tissue",
  fill_palette = tissue_colors,
  facet = ~ metric,
  facet_ncol = 2,
  p_labels = tissue_p_labels,
  point_layer = geom_jitter(width = 0.15, size = 0.6, alpha = 0.35),
  fill_lab = "Tissue",
  title = "BCR tree shape across all clones"
)

ggsave(file.path(output_dir, "bcr_tree_shape_all_trees_by_tissue.pdf"), all_tissue_plot, width = 7.2, height = 5.6)
ggsave(file.path(output_dir, "bcr_tree_shape_all_trees_by_tissue.png"), all_tissue_plot, width = 7.2, height = 5.6, dpi = 300)

matched_plot <- shape_boxplot(
  matched_plot_long,
  xvar = "tissue",
  fill_palette = tissue_colors,
  facet = ~ metric,
  facet_ncol = 2,
  p_labels = matched_p_labels,
  point_layer = geom_point(
    aes(group = selection_pair_id),
    position = position_jitter(width = 0.08, height = 0),
    size = 0.8,
    alpha = 0.45
  ),
  fill_lab = "Tissue",
  title = "BCR tree shape in SHM-matched clones"
)

ggsave(file.path(output_dir, "bcr_tree_shape_shm_matched_by_tissue.pdf"), matched_plot, width = 7.2, height = 5.6)
ggsave(file.path(output_dir, "bcr_tree_shape_shm_matched_by_tissue.png"), matched_plot, width = 7.2, height = 5.6, dpi = 300)

gc_group_plot <- shape_boxplot(
  gc_plot_data,
  xvar = "gc_group",
  fill_palette = gc_group_colors,
  facet = ~ tissue + metric,
  facet_ncol = 5,
  p_labels = gc_p_labels,
  point_layer = geom_jitter(width = 0.15, size = 0.6, alpha = 0.35),
  fill_lab = "GC presence",
  title = "BCR tree shape by GC sharing",
  rotate_x = TRUE
)

ggsave(file.path(output_dir, "bcr_tree_shape_single_vs_multi_gc.pdf"), gc_group_plot, width = 12, height = 5.8)
ggsave(file.path(output_dir, "bcr_tree_shape_single_vs_multi_gc.png"), gc_group_plot, width = 12, height = 5.8, dpi = 300)

writeLines(
  c(
    "BCR tree-shape metric definitions:",
    "trunk_length = root-to-MRCA distance for all observed tips after excluding Germline.",
    "normalized_trunk_length = trunk_length / max root-to-observed-tip distance.",
    "mean_shm = mean per-sequence SHM within each clone.",
    "GC grouping uses polygon_id on SIRUP receptor tables; clones in >1 distinct sample::polygon_id are multiple GCs."
  ),
  file.path(output_dir, "analysis_notes.txt")
)

message("Wrote BCR tree-shape metrics, tests, and plots to: ", output_dir)
