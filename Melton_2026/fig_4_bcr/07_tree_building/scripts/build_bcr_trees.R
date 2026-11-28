#!/usr/bin/env Rscript

# Build BCR lineage trees for the multi-sample thymus and tonsil SIRUP objects.
#
# The two SIRUP objects already hold the chimera-filtered clones AND germlines
# (germline_alignment_d_mask, built in-object in step 01), and each object is
# itself tissue-POOLED:
#   - thymus object = mg_thymus_slice1 + mg_thymus_slice2
#   - tonsil object = engblom_tonsil_section_{12,16,17,21,31,32}
# So building trees on the whole object = one tissue-pooled tree set. Trees are
# built THROUGH the SIRUP wrappers formatSpatialClones() -> getSpatialTrees()
# (dowser underneath), which carry the SIRUP `sample` field into the dowser clone
# data as a trait so per-section identity can be re-joined downstream.

suppressPackageStartupMessages({
  library(dplyr)
  library(dowser)
  library(alakazam)
})

paths_file <- Sys.getenv("MS_FIG3_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R"))
if (!file.exists(paths_file)) paths_file <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R")
source(paths_file)
if (identical(Sys.getenv("SIRUP_INSTALLED", ""), "1")) library(SIRUP) else devtools::load_all(sirup_path, quiet = TRUE)
set.seed(74727L)  # reproducibility seed (SIRUP)

output_dir <- tree_building_dir
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# `clone_id` is the clone key; everything else is carried as a trait so
# tissue_seq_id / sample / barcode_10x can be re-joined to spatial coordinates in
# steps 10 and 12.
tree_metadata_columns <- c(
  "sample",
  "sample_id",
  "tissue_sample",
  "barcode_10x",
  "barcode_10x_sample",
  "tissue_seq_id",
  "clone_id"
)

# tissue = short tissue name; object_rds = multi-sample SIRUP object; prefix =
# output clone-table filename stem.
tissue_specs <- list(
  list(tissue = "tonsil", object_rds = file.path(shm_dir, "tonsil_sirup_shm.rds"),
       prefix = "clones_tonsil_all_sections_igh"),
  list(tissue = "thymus", object_rds = file.path(shm_dir, "thymus_sirup_shm.rds"),
       prefix = "clones_thymus_spatial_only_igh")
)

for (spec in tissue_specs) {
  message("\n=== Building BCR trees: ", spec$tissue, " ===")
  obj <- readSIRUP(spec$object_rds)

  # IN-OBJECT: add a verbatim tree_id = tissue_seq_id column to the receptor
  # table, so formatSpatialClones() can use id = "tree_id". This keeps the
  # dowser tip ids tissue-unique across pooled sections while leaving the
  # original tissue_seq_id column intact as a separate trait.
  obj <- updateReceptors(obj, function(r) dplyr::mutate(r, tree_id = as.character(tissue_seq_id)), slot = "bcr")

  # Drop receptors with no clone assignment before tree building.
  obj <- updateReceptors(obj, function(r) {
    dplyr::filter(r, !is.na(clone_id), clone_id != "")
  }, slot = "bcr")

  # formatSpatialClones() wraps dowser::formatClones() on the object's receptor
  # table and also auto-adds the SIRUP `sample` field as a trait. Germlines are
  # already in the object (germline_alignment_d_mask), so no createGermlines here.
  obj <- formatSpatialClones(
    obj,
    slot = "bcr",
    analysis_name = "f_clones",
    id = "tree_id",
    traits = tree_metadata_columns,
    columns = setdiff(tree_metadata_columns, "clone_id")
  )

  # getSpatialTrees() wraps dowser::getTrees(). sub_model is forwarded through
  # getSpatialTrees' ... to getTrees.
  obj <- getSpatialTrees(
    obj,
    slot = "bcr",
    f_clones_analysis = "f_clones",
    analysis_name = "trees",
    build = "pml",
    sub_model = "HKY",
    nproc = 25
  )

  formatted_clones <- getAnalysis(obj, "f_clones")
  trees <- getAnalysis(obj, "trees")
  # tree_input = the germline'd, clone-filtered receptor table that fed tree
  # building.
  tree_input <- getReceptors(obj, slot = "bcr") %>% as.data.frame()

  saveRDS(tree_input,       file.path(output_dir, paste0(spec$prefix, "_tree_input.rds")))
  saveRDS(formatted_clones, file.path(output_dir, paste0(spec$prefix, "_formatted_clones.rds")))
  saveRDS(trees,            file.path(output_dir, paste0(spec$prefix, "_trees.rds")))
  # Also persist the object with the stored f_clones + trees analyses.
  saveSIRUP(obj, file.path(output_dir, paste0(spec$tissue, "_sirup_trees.rds")))

  message("  ", spec$tissue, ": ", nrow(trees), " clone trees built and stored.")
}

message("\nBCR lineage trees saved to: ", output_dir)
