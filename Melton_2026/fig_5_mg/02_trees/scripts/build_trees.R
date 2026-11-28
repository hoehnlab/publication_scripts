#!/usr/bin/env Rscript

# Fig 5 (multisample) trees: lineage trees for every clone seen in BOTH spatial
# thymus and bulk blood. The clone source is getReceptors(obj) (barcode_10x is
# already on the spatial rows, so no per-slice lookup is needed).
# Set FIG5_MAX_CLONES=N for a smoke test over the first N shared clones.

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(dowser); library(alakazam)
})
source(file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_5_mg/00_shared/scripts/paths_ms.R"))
devtools::load_all(sirup_path, quiet = TRUE)
output_dir <- fig5ms_analysis_dir("02_trees")
set.seed(20260805)
total_target <- 150L
min_bulk_thymus <- 50L

obj <- readSIRUP(mg_multisample_rds)
pooled_clones <- as.data.frame(getReceptors(obj, slot = "BCR")) %>%
  mutate(clone_id = as.character(clone_id), tissue_sample = as.character(tissue_sample),
         tissue_seq_id = as.character(tissue_seq_id), barcode_10x = as.character(barcode_10x)) %>%
  filter(!is.na(clone_id), nzchar(clone_id)) %>%
  mutate(source_group = case_when(
    tissue_sample %in% spatial_thymus_samples ~ "spatial_thymus",
    tissue_sample %in% bulk_thymus_samples ~ "bulk_thymus",
    tissue_sample %in% blood_month0_samples ~ "blood_month0",
    tissue_sample %in% blood_month12_samples ~ "blood_month12", TRUE ~ NA_character_)) %>%
  filter(!is.na(source_group))

spatial_clone_ids <- pooled_clones %>% filter(source_group == "spatial_thymus") %>% distinct(clone_id) %>% pull(clone_id)
blood_clone_ids   <- pooled_clones %>% filter(source_group %in% c("blood_month0", "blood_month12")) %>% distinct(clone_id) %>% pull(clone_id)
shared_clone_ids  <- intersect(spatial_clone_ids, blood_clone_ids)
message("Clones with spatial thymus AND bulk blood sequences: ", length(shared_clone_ids))

max_clones <- suppressWarnings(as.integer(Sys.getenv("FIG5_MAX_CLONES", "")))
if (!is.na(max_clones) && max_clones > 0) { shared_clone_ids <- head(shared_clone_ids, max_clones); message("FIG5_MAX_CLONES: ", length(shared_clone_ids)) }

tree_input <- pooled_clones %>% filter(clone_id %in% shared_clone_ids) %>%
  mutate(tree_id = make.unique(tissue_seq_id), plot_group = source_group)

downsample_clone <- function(clone_data) {
  if (nrow(clone_data) <= total_target) return(clone_data)
  is_bulk_thymus <- clone_data$source_group == "bulk_thymus"
  keep_non_bulk <- clone_data[!is_bulk_thymus, , drop = FALSE]
  bulk_thymus <- clone_data[is_bulk_thymus, , drop = FALSE]
  n_keep_bulk <- max(min_bulk_thymus, total_target - nrow(keep_non_bulk))
  if (nrow(bulk_thymus) > n_keep_bulk) bulk_thymus <- bulk_thymus[sample(nrow(bulk_thymus), n_keep_bulk), , drop = FALSE]
  bind_rows(keep_non_bulk, bulk_thymus)
}
downsampled_tree_input <- bind_rows(lapply(split(tree_input, tree_input$clone_id), downsample_clone))
write.csv(downsampled_tree_input %>% count(clone_id, source_group, name = "n_sequences"),
          file.path(output_dir, "downsampled_clone_source_counts.csv"), row.names = FALSE)
write.csv(downsampled_tree_input %>% count(clone_id, name = "n_sequences_after_downsampling"),
          file.path(output_dir, "shared_clone_tree_index.csv"), row.names = FALSE)

if (!dir.exists(imgt_dir)) stop("IMGT germline directory not found: ", imgt_dir)
germline_refs <- readIMGT(imgt_dir)
full_tree_input <- createGermlines(downsampled_tree_input, germline_refs, id = "tree_id", trim_lengths = TRUE, force_trim = TRUE)
# `sample` is carried through so the multisample plotting API can route each tip
# to its spatial image (plotSpatialCloneTreePairs now requires it on tip data).
full_formatted_clones <- formatClones(full_tree_input, id = "tree_id",
  traits = c("sample", "tissue_sample", "source_group", "tissue_seq_id", "barcode_10x", "plot_group", "clone_id"))
full_trees <- getTrees(full_formatted_clones, nproc = 8, build = "pml", sub_model = "HKY")

tree_tip_traits <- bind_rows(lapply(full_trees$data, function(x) x@data)) %>%
  select(sequence_id, clone_id, tissue_sample, source_group, tissue_seq_id, barcode_10x)
saveRDS(full_trees, file.path(output_dir, "full_trees.rds"))
write.csv(tree_tip_traits, file.path(output_dir, "tree_tip_traits.csv"), row.names = FALSE)
message("Built and saved ", length(full_trees$data), " trees to: ", output_dir)
cat("DONE_TREES\n")
