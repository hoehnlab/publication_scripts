#!/usr/bin/env Rscript

# Build the two patristic-distance panels for the spatial BCR figure.
#
# Panel 1: within-clone, within-SAMPLE pairs of spatial tips, comparing patristic
#          distance with physical distance.
# Panel 2: within-clone, within-SAMPLE pairs of tips assigned to GCs, comparing
#          same-GC and different-GC patristic distances.
#
# SPATIAL-CRITICAL MULTISAMPLE RULE
# ---------------------------------
# There are only TWO objects, each pooling several physical sections. A single
# pooled clone tree can therefore contain tips from DIFFERENT sections. Euclidean
# distance between tips in different sections is meaningless (different coordinate
# planes), so we:
#   1. call spatialCoordinateTable(obj) on the multi-sample object -- it returns a
#      `sample` column -- and key coordinates by (sample, cell);
#   2. compute the tissue-diagonal normalization PER SAMPLE (per section), not over
#      the pooled coordinate frame;
#   3. form tip pairs and physical distances ONLY between tips that share the SAME
#      `sample`; tips from different samples are never paired.
# The pruned-tree patristic distance is computed per (tree, sample) subset.

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(tibble)
  library(data.table)
})

paths_file <- Sys.getenv("MS_FIG3_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R"))
if (!file.exists(paths_file)) paths_file <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R")
source(paths_file)
if (identical(Sys.getenv("SIRUP_INSTALLED", ""), "1")) library(SIRUP) else devtools::load_all(sirup_path, quiet = TRUE)
set.seed(74727L)  # reproducibility seed (SIRUP)

output_dir <- patristic_dir
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

tree_paths <- list(
  tonsil = file.path(tree_building_dir, "clones_tonsil_all_sections_igh_trees.rds"),
  thymus = file.path(tree_building_dir, "clones_thymus_spatial_only_igh_trees.rds")
)

# One multi-sample SIRUP object per tissue (as written by step 05).
object_paths <- list(
  tonsil = file.path(shm_dir, "tonsil_sirup_shm.rds"),
  thymus = file.path(shm_dir, "thymus_sirup_shm.rds")
)

pair_results <- list()
pair_index <- 0L

for (tissue_name in names(object_paths)) {
  sirup_object <- readSIRUP(object_paths[[tissue_name]])
  tree_set <- readRDS(tree_paths[[tissue_name]])

  receptor_data <- getReceptors(sirup_object, slot = "bcr") %>% as.data.frame()
  spatial_id_col <- "barcode_10x"
  if (!all(c(spatial_id_col, "clone_id", "polygon_id", "sample") %in% names(receptor_data))) next

  # Multi-sample coordinate table. It carries a `sample` column; the sign of the
  # y-axis does not affect Euclidean distances. Coordinates are keyed by
  # (sample, cell) because a 10x barcode can repeat across sections.
  coordinates <- spatialCoordinateTable(
    sirup_object,
    image_scale = image_scale,
    swap_coords = swap_coords
  ) %>%
    filter(is.finite(x), is.finite(.sirup_y)) %>%
    transmute(
      sample = as.character(sample),
      spatial_id = as.character(cell),
      x = as.numeric(x),
      y = as.numeric(.sirup_y)
    ) %>%
    distinct(sample, spatial_id, .keep_all = TRUE)

  # PER-SAMPLE tissue diagonal via SIRUP's spatialCoordinateExtents(by = "sample"):
  # normalization stays in each section's own plane, never across the pooled frame.
  sample_extents <- spatialCoordinateExtents(sirup_object, by = "sample",
                                             image_scale = image_scale, swap_coords = swap_coords)
  diagonal_by_sample <- setNames(sample_extents$diagonal, sample_extents$sample)

  # tissue_seq_id is globally unique and each receptor belongs to exactly one
  # section, so a single lookup keyed by tissue_seq_id resolves to that receptor's
  # own-section coordinates once joined by (sample, spatial_id).
  receptor_lookup <- receptor_data %>%
    transmute(
      tissue_seq_id = if ("tissue_seq_id" %in% names(receptor_data)) as.character(tissue_seq_id) else as.character(sequence_id),
      sample = as.character(sample),
      spatial_id = as.character(.data[[spatial_id_col]]),
      receptor_clone_id = as.character(clone_id)
    ) %>%
    distinct(tissue_seq_id, .keep_all = TRUE) %>%
    left_join(coordinates, by = c("sample", "spatial_id"))

  gc_lookup <- receptor_data %>%
    transmute(
      tissue_seq_id = if ("tissue_seq_id" %in% names(receptor_data)) as.character(tissue_seq_id) else as.character(sequence_id),
      polygon = as.character(polygon_id)
    ) %>%
    filter(!is.na(polygon), polygon != "") %>%
    distinct(tissue_seq_id, .keep_all = TRUE)

  for (tree_i in seq_len(nrow(tree_set))) {
    tree <- tree_set$trees[[tree_i]]
    if (is.null(tree) || length(tree$tip.label) < 2L) next

    clone_data <- as.data.frame(tree_set$data[[tree_i]]@data)
    if (!"sample" %in% names(clone_data)) {
      stop("Tree data are missing the sample column needed for within-sample patristic analysis.")
    }
    tip_data_all <- clone_data %>%
      filter(sequence_id %in% tree$tip.label, sequence_id != "Germline") %>%
      mutate(
        tree_tip_id = as.character(sequence_id),
        tissue_seq_id = as.character(tissue_seq_id),
        sample_id = as.character(sample),
        clone_id = as.character(clone_id)
      ) %>%
      left_join(receptor_lookup, by = "tissue_seq_id", suffix = c("", "_receptor")) %>%
      left_join(gc_lookup, by = "tissue_seq_id") %>%
      filter(
        !is.na(sample_id),
        !is.na(x),
        !is.na(y),
        !is.na(clone_id)
      )

    if (nrow(tip_data_all) < 2L) next

    # WITHIN-SAMPLE ONLY: never pair tips from different physical sections. Split
    # the clone's tips by `sample` and build pairs inside each section separately.
    for (this_sample in unique(tip_data_all$sample_id)) {
      tip_data <- tip_data_all[tip_data_all$sample_id == this_sample, , drop = FALSE]
      if (nrow(tip_data) < 2L) next

      sample_diagonal <- unname(diagonal_by_sample[[this_sample]])
      if (is.null(sample_diagonal) || !is.finite(sample_diagonal)) next

      # Patristic distances use the pooled tissue tree pruned to THIS section's
      # tips.
      spatial_tree <- ape::keep.tip(tree, tip_data$tree_tip_id)
      tip_labels <- spatial_tree$tip.label
      patristic_matrix <- tipPatristicMatrix(spatial_tree, tip_labels)
      pair_indices <- combn(seq_len(nrow(tip_data)), 2L)
      pair_data <- tibble(
        sample = this_sample,
        clone_id = tip_data$clone_id[[1]],
        tip_1 = tip_data$tree_tip_id[pair_indices[1, ]],
        tip_2 = tip_data$tree_tip_id[pair_indices[2, ]],
        tissue_seq_id_1 = tip_data$tissue_seq_id[pair_indices[1, ]],
        tissue_seq_id_2 = tip_data$tissue_seq_id[pair_indices[2, ]],
        spatial_id_1 = tip_data$spatial_id[pair_indices[1, ]],
        spatial_id_2 = tip_data$spatial_id[pair_indices[2, ]],
        x_1 = tip_data$x[pair_indices[1, ]],
        y_1 = tip_data$y[pair_indices[1, ]],
        x_2 = tip_data$x[pair_indices[2, ]],
        y_2 = tip_data$y[pair_indices[2, ]],
        polygon_1 = tip_data$polygon[pair_indices[1, ]],
        polygon_2 = tip_data$polygon[pair_indices[2, ]],
        patristic_distance = patristic_matrix[cbind(tip_labels[pair_indices[1, ]], tip_labels[pair_indices[2, ]])]
      ) %>%
        mutate(
          physical_distance_native = sqrt((x_1 - x_2)^2 + (y_1 - y_2)^2),
          physical_distance_normalized = physical_distance_native / sample_diagonal,
          same_gc = !is.na(polygon_1) & !is.na(polygon_2) & polygon_1 == polygon_2,
          gc_comparison = case_when(
            is.na(polygon_1) | is.na(polygon_2) ~ NA_character_,
            polygon_1 == polygon_2 ~ "same_gc",
            TRUE ~ "different_gc"
          ),
          tissue = tissue_name,
          n_tips_in_tree = nrow(tip_data),
          sample_diagonal_native = sample_diagonal
        )

      pair_index <- pair_index + 1L
      pair_results[[pair_index]] <- pair_data
    }
  }
}

pair_table <- bind_rows(pair_results)

if (nrow(pair_table) == 0L) {
  stop("No within-clone, within-sample spatial tip pairs were generated.")
}

gc_pair_table <- pair_table %>%
  filter(!is.na(gc_comparison))

sample_panel_1_summary <- pair_table %>%
  group_by(sample) %>%
  summarise(
    n_pairs = n(),
    n_clones = n_distinct(clone_id),
    spearman_native = suppressWarnings(cor(physical_distance_native, patristic_distance, method = "spearman", use = "complete.obs")),
    spearman_normalized = suppressWarnings(cor(physical_distance_normalized, patristic_distance, method = "spearman", use = "complete.obs")),
    .groups = "drop"
  )

sample_panel_2_summary <- gc_pair_table %>%
  group_by(sample, gc_comparison) %>%
  summarise(
    n_pairs = n(),
    n_clones = n_distinct(clone_id),
    median_patristic = median(patristic_distance, na.rm = TRUE),
    mean_patristic = mean(patristic_distance, na.rm = TRUE),
    .groups = "drop"
  )

fwrite(pair_table, file.path(output_dir, "within_clone_spatial_tip_pairs.csv"))
fwrite(gc_pair_table, file.path(output_dir, "within_clone_gc_tip_pairs.csv"))
fwrite(sample_panel_1_summary, file.path(output_dir, "panel_1_physical_patristic_summary.csv"))
fwrite(sample_panel_2_summary, file.path(output_dir, "panel_2_same_different_gc_summary.csv"))

# Within- vs between-GC patristic distance: mixed-effects test per tissue. Every
# tip pair is kept, but a per-clone random intercept makes the clone the unit of
# non-independence, avoiding the per-pair pseudoreplication that inflates a plain
# Wilcoxon test. This is the p-value Figure 4h reports.
# OUTSIDE-OBJECT: lmerTest::lmer -- SIRUP has no mixed-model method.
if (requireNamespace("lmerTest", quietly = TRUE)) {
  gc_mixed_input <- gc_pair_table %>%
    filter(is.finite(patristic_distance), gc_comparison %in% c("same_gc", "different_gc")) %>%
    mutate(gc = factor(if_else(gc_comparison == "same_gc", "within", "between"),
                       levels = c("within", "between")))
  gc_mixed_test <- do.call(rbind, lapply(sort(unique(gc_mixed_input$tissue)), function(tis) {
    s <- gc_mixed_input[gc_mixed_input$tissue == tis, , drop = FALSE]
    fit <- tryCatch(lmerTest::lmer(patristic_distance ~ gc + (1 | clone_id), data = s),
                    error = function(e) NULL)
    est <- NA_real_; pval <- NA_real_
    if (!is.null(fit)) {
      co <- summary(fit)$coefficients
      est <- co["gcbetween", "Estimate"]; pval <- co["gcbetween", "Pr(>|t|)"]
    }
    data.frame(tissue = tis, n_pairs = nrow(s), n_clones = length(unique(s$clone_id)),
               estimate_between_minus_within = est, p_value = pval)
  }))
  fwrite(gc_mixed_test, file.path(output_dir, "within_between_gc_mixed_test.tsv"), sep = "\t")
  message("Within/between-GC mixed test: ",
          paste(gc_mixed_test$tissue, signif(gc_mixed_test$p_value, 3), collapse = "; "))
} else {
  warning("lmerTest not installed; skipping within/between-GC mixed-model test.", call. = FALSE)
}

panel_1_native <- ggplot(
  pair_table,
  aes(x = physical_distance_native, y = patristic_distance, color = sample)
) +
  geom_point(alpha = 0.18, size = 0.35) +
  facet_wrap(~tissue, scales = "free") +
  scale_color_viridis_d() +
  labs(
    x = "Physical distance (native SIRUP coordinates)",
    y = "Patristic distance",
    title = "Within-clone patristic distance versus physical distance"
  ) +
  theme_bw()

panel_1_normalized <- ggplot(
  pair_table,
  aes(x = physical_distance_normalized, y = patristic_distance, color = sample)
) +
  geom_point(alpha = 0.18, size = 0.35) +
  facet_wrap(~tissue, scales = "free") +
  scale_color_viridis_d() +
  labs(
    x = "Physical distance / maximum tissue diagonal",
    y = "Patristic distance",
    title = "Normalized physical distance versus patristic distance"
  ) +
  theme_bw()

panel_2 <- ggplot(gc_pair_table, aes(x = gc_comparison, y = patristic_distance, fill = gc_comparison)) +
  geom_violin(scale = "width", trim = TRUE) +
  geom_boxplot(width = 0.18, outlier.shape = NA, fill = "white") +
  facet_wrap(~sample, scales = "free_y") +
  scale_fill_manual(values = c(same_gc = "#4C72B0", different_gc = "#DD8452")) +
  labs(
    x = NULL,
    y = "Patristic distance",
    title = "Within-clone patristic distance within versus between GCs"
  ) +
  theme_bw() +
  theme(legend.position = "none")

ggsave(file.path(output_dir, "panel_1_native_physical_distance.png"), panel_1_native, width = 10, height = 7, dpi = 300)
ggsave(file.path(output_dir, "panel_1_normalized_physical_distance.png"), panel_1_normalized, width = 10, height = 7, dpi = 300)
ggsave(file.path(output_dir, "panel_2_same_different_gc.png"), panel_2, width = 10, height = 7, dpi = 300)

message("Wrote ", nrow(pair_table), " within-clone spatial tip pairs and ", nrow(gc_pair_table), " GC-classified pairs to: ", output_dir)
