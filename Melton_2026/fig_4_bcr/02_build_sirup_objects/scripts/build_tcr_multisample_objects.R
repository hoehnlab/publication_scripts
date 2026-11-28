#!/usr/bin/env Rscript

# Build multi-sample SIRUP objects for TCR (TRB), parallel to the BCR (IGH)
# objects in this same directory.
#
# For TRB it:
#   * reads the reprocessed TCR consensus (processing_thymus/output/<s>/tcr/*db-pass)
#   * TWO objects: thymus (kh01+kh02) and tonsil (the 6 Engblom sections)
#   * same section Seurats + GC polygons as the BCR / fig2 objects
#   * clones built in-object with scoper::identicalClones (TCR standard:
#     clone = identical nucleotide junction within the same V/J). NO
#     createGermlines, NO SHM chimera filter, NO trees -- TRBs do not somatically
#     hypermutate, so those BCR steps do not apply.
#
# Parameter notes:
#   - Clone method: identicalClones(method = "nt").
#   - No createGermlines or slideWindowDb chimera filter (BCR/SHM-only).
#   - resolved_length >= 250 nt gate is a BCR-SHM-era filter (full IGH-V
#     coverage). It drops ~31% of thymus / ~15% of tonsil productive TRBs. Relax
#     `MIN_RESOLVED_LEN` below if a TCR analysis wants shorter but still valid TRBs.

suppressPackageStartupMessages({
  library(dplyr); library(stringr); library(airr); library(scoper); library(Seurat); library(ggplot2)
})

paths_file <- Sys.getenv("MS_FIG3_PATHS",
  file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R"))
if (!file.exists(paths_file)) paths_file <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R")
source(paths_file)
if (identical(Sys.getenv("SIRUP_INSTALLED", ""), "1")) library(SIRUP) else devtools::load_all(sirup_path, quiet = TRUE)
set.seed(74727L)

MIN_RESOLVED_LEN <- 250L   # see parameter notes above

# --- TCR consensus paths ------------------------------------------------------
# The *_tcr_db_pass vars are defined in paths.R (tonsil = processing_tonsil,
# thymus = processing_thymus), parallel to the *_bcr_db_pass vars. Just check.
stopifnot(length(tonsil_tcr_db_pass) == 1L, length(kh01_tcr_db_pass) == 1L, length(kh02_tcr_db_pass) == 1L)

# TCR object output paths (alongside the BCR *_multisample_sirup.rds).
thymus_tcr_rds <- file.path(objects_dir, "thymus_tcr_multisample_sirup.rds")
tonsil_tcr_rds <- file.path(objects_dir, "tonsil_tcr_multisample_sirup.rds")

read_section_seurats <- function(specs) setNames(lapply(specs$spatial_path, readRDS), specs$dataset)

# Build TCR clones IN-OBJECT: identical nucleotide junction within V/J. No
# germlines / chimera filter (SHM concepts that do not apply to TCR).
add_tcr_clones <- function(obj, tissue) {
  message("  clustering TCR clones in-object (identicalClones, nt) ...")
  obj <- updateReceptors(obj, identicalClones,
    method = "nt", cell_id = "tissue_seq_id", summarize_clones = FALSE, nproc = 8)
  message("    ", tissue, ": ", n_distinct(getReceptors(obj)$clone_id), " clones.")
  obj
}

# Add the section GC polygons (the fig2 GC polygon CSVs).
add_polygons <- function(obj, specs) {
  poly_csv <- setNames(specs$polygon_path, specs$dataset)
  stopifnot(all(file.exists(poly_csv)))
  addPolygons(obj, polygons_path = poly_csv)
}

# -----------------------------------------------------------------------------
# Tonsil: six Engblom sections pooled into one clone universe / one object.
# -----------------------------------------------------------------------------
message("\n=== Tonsil TCR object ===")
tonsil_tcrs <- airr::read_rearrangement(tonsil_tcr_db_pass) %>%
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
  filter(productive, !is.na(sample_id), resolved_length >= MIN_RESOLVED_LEN, locus == "TRB",
         !is.na(v_call), v_call != "", !is.na(j_call), j_call != "",
         !is.na(junction), junction != "",
         # QC: drop junctions with ambiguous bases (N) or gaps (-) (UMI consensus).
         !grepl("[^ACGT]", toupper(junction)),
         sample %in% tonsil_specs$dataset)

message("  receptors: ", nrow(tonsil_tcrs), " across ", n_distinct(tonsil_tcrs$sample), " sections.")
tonsil_obj <- createSIRUP(
  spatial = read_section_seurats(tonsil_specs), receptors = tonsil_tcrs,
  spatial_id = "barcode_10x", sample_id = "sample", locus = "locus", count = "consensus_count",
  image_scale = image_scale, swap_coords = swap_coords,
  metadata = list(universe = "tonsil_all_sections", receptor = "TRB"))
tonsil_obj <- add_tcr_clones(tonsil_obj, "tonsil")
tonsil_obj <- add_polygons(tonsil_obj, tonsil_specs)
saveSIRUP(tonsil_obj, tonsil_tcr_rds)
rec <- getReceptors(tonsil_obj)
message("  saved: ", tonsil_tcr_rds, " | clones: ", n_distinct(rec$clone_id),
        " | receptors with polygon_id: ", sum(!is.na(rec$polygon_id)), " of ", nrow(rec))

# -----------------------------------------------------------------------------
# Thymus: two spatial slices (KH01/KH02) pooled into one clone universe / object.
# -----------------------------------------------------------------------------
message("\n=== Thymus TCR object ===")
prep_thymus <- function(path, sample_name, tissue_sample) {
  airr::read_rearrangement(path) %>%
    mutate(sequence_id = sub("^([0-9]+),(.+)$", "\\2_\\1", sequence_id),
           tissue_sample = tissue_sample, sample_id = tissue_sample, sample = sample_name)
}
thymus_tcrs <- bind_rows(
  prep_thymus(kh01_tcr_db_pass, "mg_thymus_slice1", "visium_thymus_KH01"),
  prep_thymus(kh02_tcr_db_pass, "mg_thymus_slice2", "visium_thymus_KH02")
) %>%
  mutate(
    barcode_10x = paste0(str_extract(sequence_id, "^[ACGT]+"), "-1"),
    barcode_10x_sample = paste(sample, barcode_10x, sep = "__"),
    tissue_seq_id = paste0(tissue_sample, "_", sequence_id),
    resolved_length = str_count(sequence_alignment, "[ACGT]"),
    consensus_count = as.integer(consensus_count)
  ) %>%
  filter(productive, resolved_length >= MIN_RESOLVED_LEN, locus == "TRB",
         !is.na(v_call), v_call != "", !is.na(j_call), j_call != "",
         !is.na(junction), junction != "",
         # QC: drop junctions with ambiguous bases (N) or gaps (-) (UMI consensus).
         !grepl("[^ACGT]", toupper(junction)))

message("  receptors: ", nrow(thymus_tcrs), " across ", n_distinct(thymus_tcrs$sample), " slices.")
thymus_obj <- createSIRUP(
  spatial = read_section_seurats(thymus_specs), receptors = thymus_tcrs,
  spatial_id = "barcode_10x", sample_id = "sample", locus = "locus", count = "consensus_count",
  image_scale = image_scale, swap_coords = swap_coords,
  metadata = list(universe = "thymus_spatial_only", receptor = "TRB"))
thymus_obj <- add_tcr_clones(thymus_obj, "thymus")
thymus_obj <- add_polygons(thymus_obj, thymus_specs)
saveSIRUP(thymus_obj, thymus_tcr_rds)
rec <- getReceptors(thymus_obj)
message("  saved: ", thymus_tcr_rds, " | clones: ", n_distinct(rec$clone_id),
        " | receptors with polygon_id: ", sum(!is.na(rec$polygon_id)), " of ", nrow(rec))

# Sanity overlays (polygons on the sections).
ggsave(file.path(objects_dir, "thymus_tcr_gc_polygons_overlay.png"),
       plotSpatialPolygons(thymus_obj, label = TRUE, combine_sample_plots = TRUE),
       width = 10, height = 6, dpi = 200)
ggsave(file.path(objects_dir, "tonsil_tcr_gc_polygons_overlay.png"),
       plotSpatialPolygons(tonsil_obj, label = TRUE, combine_sample_plots = TRUE),
       width = 10, height = 6, dpi = 200)

message("\nDone: TCR multi-sample objects written next to the BCR objects.")
