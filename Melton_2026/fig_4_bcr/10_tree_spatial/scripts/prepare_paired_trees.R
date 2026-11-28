#!/usr/bin/env Rscript

# Prepare the paired BCR tree + spatial data for the 30 largest pooled clones in
# thymus and tonsil.
#
# The lookup is built from the TWO multi-sample objects (thymus, tonsil) via
# getReceptors(), which already carry the `sample` field. tissue_seq_id is
# globally unique, so a single combined lookup resolves every tip to its own
# section.
#
# This does the SLOW work (spatial-id join, top-30 selection, tip clustering,
# per-sample plot-group / cluster / Section annotation) and SAVES the prepared
# trees. plot_paired_trees.R only loads and plots.
#
# Top-30 selection: desc n_sequences, n_tree_tips, clone_id. clusterTreesTips()
# settings: k = 8, monophyletic_clades, cut_terminal_edges = FALSE.

suppressPackageStartupMessages({
  library(dplyr)
  library(dowser)
})

paths_file <- Sys.getenv("MS_FIG3_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R"))
if (!file.exists(paths_file)) paths_file <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R")
source(paths_file)
if (identical(Sys.getenv("SIRUP_INSTALLED", ""), "1")) library(SIRUP) else devtools::load_all(sirup_path, quiet = TRUE)
set.seed(74727L)  # reproducibility seed (SIRUP)

output_dir <- tree_spatial_dir
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Sample labels for every dataset, derived with the shared helper (e.g.
# "mg_thymus_slice1" -> "Thymus 1", "engblom_tonsil_section_12" -> "Tonsil 12").
sample_labels <- setNames(
  bcr_sample_label(sample_specs$dataset),
  sample_specs$dataset
)

# Datasets per tissue, in paths.R order.
tissue_samples <- list(
  thymus = thymus_specs$dataset,
  tonsil = tonsil_specs$dataset
)

sample_colors <- c(
  "Thymus 1" = "#762A83",
  "Thymus 2" = "#C2A5CF",
  "Tonsil 12" = "#1B7837",
  "Tonsil 16" = "#5AAE61",
  "Tonsil 17" = "#A6DBA0",
  "Tonsil 21" = "#01665E",
  "Tonsil 31" = "#35978F",
  "Tonsil 32" = "#80CDC1"
)

cluster_labels <- paste0("cluster_", seq_len(8))

# One multi-sample SIRUP object per tissue (written by step 05).
object_paths <- c(
  thymus = file.path(shm_dir, "thymus_sirup_shm.rds"),
  tonsil = file.path(shm_dir, "tonsil_sirup_shm.rds")
)

# Combined tissue_seq_id -> spatial-id lookup across both multi-sample objects.
# The `sample` field (spatial_sample) comes straight from each object's receptor
# table, so a tip joins to its own section even though 10x barcodes repeat across
# sections.
spatial_lookup_list <- list()
for (tissue_name in names(object_paths)) {
  spatial_lookup_list[[tissue_name]] <- getReceptors(readSIRUP(object_paths[[tissue_name]]), slot = "bcr") %>%
    as.data.frame() %>%
    select(tissue_seq_id, sequence_id, barcode_10x, sample) %>%
    mutate(
      spatial_sample = as.character(sample),
      spatial_id = as.character(barcode_10x),
      barcode_10x_sample = paste(spatial_sample, spatial_id, sep = "__")
    )
}
spatial_lookup <- bind_rows(spatial_lookup_list) %>%
  distinct(tissue_seq_id, .keep_all = TRUE)

tree_paths <- c(
  thymus = file.path(tree_building_dir, "clones_thymus_spatial_only_igh_trees.rds"),
  tonsil = file.path(tree_building_dir, "clones_tonsil_all_sections_igh_trees.rds")
)

tree_objects <- list()
top_clone_tables <- list()
for (tissue_name in names(tree_paths)) {
  trees <- readRDS(tree_paths[[tissue_name]])

  # Add SIRUP spatial IDs to the Dowser clone data. The trees retain all tips;
  # plotSpatialCloneTreePairs() will display only spatially matched tips in
  # each SIRUP tissue panel.
  for (tree_index in seq_along(trees$data)) {
    tree_data <- trees$data[[tree_index]]@data %>%
      select(-any_of(c("spatial_id", "spatial_sample"))) %>%
      left_join(
        spatial_lookup %>% select(tissue_seq_id, spatial_sample, spatial_id, barcode_10x_sample),
        by = "tissue_seq_id"
      )
    trees$data[[tree_index]]@data <- tree_data
  }

  clone_summary <- bind_rows(lapply(seq_along(trees$data), function(i) {
    clone_data <- trees$data[[i]]@data
    tibble(
      clone_id = as.character(trees$clone_id[[i]]),
      n_tree_tips = nrow(clone_data),
      n_sequences = if ("collapse_count" %in% names(clone_data)) {
        sum(as.numeric(clone_data$collapse_count), na.rm = TRUE)
      } else {
        nrow(clone_data)
      }
    )
  })) %>%
    arrange(desc(n_sequences), desc(n_tree_tips), clone_id) %>%
    slice_head(n = 30) %>%
    mutate(tissue = tissue_name, rank = row_number(), .before = 1)

  tree_objects[[tissue_name]] <- trees
  top_clone_tables[[tissue_name]] <- clone_summary
  write.csv(
    clone_summary,
    file.path(output_dir, paste0(tissue_name, "_top30_clone_selection.csv")),
    row.names = FALSE
  )
}

top_clone_summary <- bind_rows(top_clone_tables)
write.csv(top_clone_summary, file.path(output_dir, "top30_clone_selection_all_tissues.csv"), row.names = FALSE)

# For each (tissue, sample), build the clustered, annotated tree subset ready to
# plot, and store it as one "plot job". plot_paired_trees.R consumes these.
plot_jobs <- list()
for (tissue_name in names(tree_objects)) {
  trees <- tree_objects[[tissue_name]]
  clone_ids <- top_clone_tables[[tissue_name]]$clone_id
  sample_names <- tissue_samples[[tissue_name]]

  for (sample_name in sample_names) {
    sample_clone_ids <- unique(unlist(lapply(seq_along(trees$data), function(i) {
      if (!as.character(trees$clone_id[[i]]) %in% clone_ids) return(character())
      clone_data <- trees$data[[i]]@data
      if (any(clone_data$spatial_sample == sample_name, na.rm = TRUE)) as.character(trees$clone_id[[i]]) else character()
    })))
    sample_clone_ids <- intersect(clone_ids, sample_clone_ids)
    if (!length(sample_clone_ids)) next

    other_sample_labels <- unname(sample_labels[setdiff(sample_names, sample_name)])
    plot_group_levels <- c(cluster_labels, other_sample_labels)
    current_section_label <- unname(sample_labels[[sample_name]])
    section_shapes <- setNames(c(21, 22), c(current_section_label, "Other sections"))

    sample_tree_rows <- as.character(trees$clone_id) %in% as.character(sample_clone_ids)
    sample_trees <- trees[sample_tree_rows, , drop = FALSE]
    for (tree_index in seq_along(sample_trees$data)) {
      tree_data <- sample_trees$data[[tree_index]]@data %>%
        mutate(
          spatial_sample_label = unname(sample_labels[as.character(spatial_sample)]),
          plot_group_seed = if_else(
            as.character(spatial_sample) == sample_name,
            "cluster_current",
            spatial_sample_label
          )
        )
      sample_trees$data[[tree_index]]@data <- tree_data
    }

    # Cluster ALL tips across the whole tree (the clusterTreesTips default), so
    # every tip -- current section and others -- gets a tree cluster and is
    # coloured by cluster. Section membership is shown by tip shape, not colour.
    sample_trees <- clusterTreesTips(
      sample_trees,
      k = 8,
      id = "sequence_id",
      cluster = "tree_cluster",
      method = "monophyletic_clades",
      cut_terminal_edges = FALSE
    )

    for (tree_index in seq_along(sample_trees$data)) {
      tree_data <- sample_trees$data[[tree_index]]@data %>%
        mutate(
          plot_group = case_when(
            as.character(spatial_sample) == sample_name & grepl("^tree_cluster_[0-9]+$", as.character(tree_cluster)) ~
              paste0("cluster_", sub("^tree_cluster_", "", as.character(tree_cluster))),
            !is.na(spatial_sample_label) ~ spatial_sample_label,
            TRUE ~ NA_character_
          ),
          plot_group = factor(plot_group, levels = plot_group_levels),
          plot_cluster = if_else(
            grepl("^tree_cluster_[0-9]+$", as.character(tree_cluster)),
            paste0("cluster_", sub("^tree_cluster_", "", as.character(tree_cluster))),
            NA_character_
          ),
          plot_cluster = factor(plot_cluster, levels = cluster_labels),
          Section = if_else(
            !is.na(spatial_sample) & spatial_sample == sample_name,
            unname(sample_labels[[sample_name]]),
            "Other sections"
          ),
          Section = factor(Section, levels = c(unname(sample_labels[[sample_name]]), "Other sections"))
        )
      sample_trees$data[[tree_index]]@data <- tree_data
    }

    job_key <- paste(tissue_name, sample_name, sep = "__")
    plot_jobs[[job_key]] <- list(
      tissue = tissue_name,
      sample = sample_name,
      clone_ids = sample_clone_ids,
      section_shapes = section_shapes,
      swap_coords = swap_coords,
      sample_trees = sample_trees
    )
  }
}

saveRDS(plot_jobs, file.path(output_dir, "prepared_paired_trees.rds"))
saveRDS(tree_objects, file.path(output_dir, "trees_with_sirup_spatial_ids.rds"))
message("Prepared ", length(plot_jobs), " (tissue, sample) plot jobs; saved to ",
        file.path(output_dir, "prepared_paired_trees.rds"))
