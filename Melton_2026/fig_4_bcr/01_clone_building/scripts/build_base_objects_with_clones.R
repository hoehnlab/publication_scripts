#!/usr/bin/env Rscript

# Step 01 (MULTI-SAMPLE, SIRUP-native): build the two base SIRUP objects with
# clones built INSIDE the object.
#
# It:
#   1. prepares the pooled receptor table from the raw reprocessed consensus
#      (the only step that must happen BEFORE the object exists), then
#   2. creates ONE multi-sample SIRUP object per tissue (spatial = named list of
#      the section Seurats keyed by the receptor `sample` field), then
#   3. builds clones IN-OBJECT via updateReceptors(): hierarchicalClones ->
#      createGermlines -> slideWindowDb chimera filter. Everything downstream
#      inherits the germline'd, chimera-filtered clone set from the object.
#
# Clone settings: threshold 0.1, cell_id = tissue_seq_id, summarize_clones =
# FALSE; createGermlines + default slideWindowDb chimera filter.

suppressPackageStartupMessages({
  library(dplyr); library(stringr); library(airr)
  library(scoper); library(dowser); library(shazam); library(Seurat)
})

paths_file <- Sys.getenv("MS_FIG3_PATHS",
  file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R"))
if (!file.exists(paths_file)) paths_file <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R")
source(paths_file)
if (identical(Sys.getenv("SIRUP_INSTALLED", ""), "1")) library(SIRUP) else devtools::load_all(sirup_path, quiet = TRUE)
set.seed(74727L)  # reproducibility seed (SIRUP)

stopifnot(length(tonsil_bcr_db_pass) == 1L, length(kh01_bcr_db_pass) == 1L, length(kh02_bcr_db_pass) == 1L)

# IMGT germlines for in-object createGermlines (loading a reference is inherently
# outside the object).
germline_refs <- readIMGT(imgt_path)

# Build clones INSIDE a SIRUP object: cluster -> germlines -> drop PCR chimeras.
# Each call is updateReceptors(object, fn, ...), so the object's combined AIRR
# table is updated in place and the clone field is registered automatically.
add_clones_in_object <- function(obj, tissue) {
  message("  clustering clones in-object ...")
  obj <- updateReceptors(obj, hierarchicalClones,
    threshold = 0.1, cell_id = "tissue_seq_id", summarize_clones = FALSE, nproc = 8)
  message("  creating germlines in-object ...")
  obj <- updateReceptors(obj, createGermlines, germline_refs,
    id = "tissue_seq_id", clone = "clone_id", nproc = 8)
  message("  removing PCR chimeras in-object ...")
  obj <- updateReceptors(obj, function(db) {
    chim <- slideWindowDb(db, sequenceColumn = "sequence_alignment",
                          germlineColumn = "germline_alignment_d_mask")
    message("    ", tissue, ": removing ", sum(chim, na.rm = TRUE), " chimeras of ", nrow(db), " sequences.")
    db[which(!chim), , drop = FALSE]
  })
  obj
}

read_section_seurats <- function(specs) setNames(lapply(specs$spatial_path, readRDS), specs$dataset)

# -----------------------------------------------------------------------------
# Tonsil: six Engblom sections pooled into one clone universe / one object.
# -----------------------------------------------------------------------------
message("\n=== Tonsil base object ===")
tonsil_bcrs <- airr::read_rearrangement(tonsil_bcr_db_pass) %>%
  mutate(sequence_id = sub("^([0-9]+),(.+)$", "\\2_\\1", sequence_id)) %>%
  mutate(
    sample_id = str_extract(sequence_id, "tonsil_[0-9][0-9]"),
    tissue_sample = sample_id,
    sample = paste0("engblom_tonsil_section_", str_extract(sample_id, "[0-9]+")),
    barcode_10x = str_extract(sequence_id, "^[ACGT]+-1"),
    barcode_10x_sample = paste(sample, barcode_10x, sep = "__"),
    tissue_seq_id = paste0(tissue_sample, "_", sequence_id),
    resolved_length = str_count(sequence_alignment, "[ACGT]"),
    consensus_count = as.integer(consensus_count)
  ) %>%
  filter(productive, !is.na(sample_id), resolved_length >= 250, locus == "IGH",
         !is.na(v_call), v_call != "", !is.na(j_call), j_call != "",
         !is.na(junction), junction != "",
         # QC: drop junctions with ambiguous bases (N) or gaps (-); the UMI
         # consensus leaves a few, and scoper's hierarchicalClones needs pure ACGT.
         !grepl("[^ACGT]", toupper(junction)),
         sample %in% tonsil_specs$dataset)

message("  receptors: ", nrow(tonsil_bcrs), " across ", n_distinct(tonsil_bcrs$sample), " sections.")
tonsil_obj <- createSIRUP(
  spatial = read_section_seurats(tonsil_specs), receptors = tonsil_bcrs,
  spatial_id = "barcode_10x", sample_id = "sample", locus = "locus", count = "consensus_count",
  image_scale = image_scale, swap_coords = swap_coords,
  metadata = list(universe = "tonsil_all_sections"))
tonsil_obj <- add_clones_in_object(tonsil_obj, "tonsil")
saveSIRUP(tonsil_obj, tonsil_base_rds)
message("  saved: ", tonsil_base_rds, " | clones: ", n_distinct(getReceptors(tonsil_obj)$clone_id))

# -----------------------------------------------------------------------------
# Thymus: two spatial slices (KH01/KH02) pooled into one clone universe / object.
# -----------------------------------------------------------------------------
message("\n=== Thymus base object ===")
prep_thymus <- function(path, sample_name, tissue_sample) {
  airr::read_rearrangement(path) %>%
    mutate(sequence_id = sub("^([0-9]+),(.+)$", "\\2_\\1", sequence_id),
           tissue_sample = tissue_sample, sample_id = tissue_sample, sample = sample_name)
}
thymus_bcrs <- bind_rows(
  prep_thymus(kh01_bcr_db_pass, "mg_thymus_slice1", "visium_thymus_KH01"),
  prep_thymus(kh02_bcr_db_pass, "mg_thymus_slice2", "visium_thymus_KH02")
) %>%
  mutate(
    barcode_10x = paste0(str_extract(sequence_id, "^[ACGT]+"), "-1"),
    barcode_10x_sample = paste(sample, barcode_10x, sep = "__"),
    tissue_seq_id = paste0(tissue_sample, "_", sequence_id),
    resolved_length = str_count(sequence_alignment, "[ACGT]"),
    consensus_count = as.integer(consensus_count)
  ) %>%
  filter(productive, resolved_length >= 250, locus == "IGH",
         !is.na(v_call), v_call != "", !is.na(j_call), j_call != "",
         !is.na(junction), junction != "",
         # QC: drop junctions with ambiguous bases (N) or gaps (-); the UMI
         # consensus leaves a few, and scoper's hierarchicalClones needs pure ACGT.
         !grepl("[^ACGT]", toupper(junction)))

message("  receptors: ", nrow(thymus_bcrs), " across ", n_distinct(thymus_bcrs$sample), " slices.")
thymus_obj <- createSIRUP(
  spatial = read_section_seurats(thymus_specs), receptors = thymus_bcrs,
  spatial_id = "barcode_10x", sample_id = "sample", locus = "locus", count = "consensus_count",
  image_scale = image_scale, swap_coords = swap_coords,
  metadata = list(universe = "thymus_spatial_only"))
thymus_obj <- add_clones_in_object(thymus_obj, "thymus")
saveSIRUP(thymus_obj, thymus_base_rds)
message("  saved: ", thymus_base_rds, " | clones: ", n_distinct(getReceptors(thymus_obj)$clone_id))

message("\nDone step 01: base objects with in-object clones.")
