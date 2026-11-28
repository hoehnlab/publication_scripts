#!/usr/bin/env Rscript

# Build the Fig 5 multi-sample SIRUP object FROM RAW.
#
# Inputs (raw):
#   spatial BCR AIRR : kh01/kh02 IgBLAST db-pass TSVs (paths_ms.R)
#   bulk/blood AIRR  : bulk_bcr formatted AIRR TSVs
#   spatial Seurats  : fig_2_gex reprocessed Visium objects
#   GC polygons      : fig_2_gex polygon vertex CSVs
#
# Recipe:
#   spatial id rewrite "<cluster>,<barcode>" -> "<barcode>_<cluster>",
#   extractSpatialIds -> barcode_10x (+ "-1" to match Seurat colnames);
#   pool spatial + bulk; QC (productive, resolved_length >= 250, IGH, v/j/junction
#   present); hierarchicalClones(threshold = 0.1, bulk mode); createGermlines;
#   slideWindowDb PCR-chimera filter; observedMutations (SHM). Then assemble the
#   multi-sample SIRUP object, add per-sample polygons, and compute GC dominance
#   natively.

suppressPackageStartupMessages({
  library(dplyr); library(stringr); library(tibble); library(airr)
  library(scoper); library(dowser); library(shazam); library(Seurat)
})
source(file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_5_mg/00_shared/scripts/paths_ms.R"))
devtools::load_all(sirup_path, quiet = TRUE)
out_dir <- fig5ms_analysis_dir("01_build_object")
set.seed(20260930)

# fig2 GEX inputs (Seurat objects + GC polygon CSVs) come from paths_ms.R.
fig2_obj <- fig2_seurat
poly_csv <- fig2_gc_polygons_csv
stopifnot(all(file.exists(c(kh01_bcr_db_pass, kh02_bcr_db_pass, poly_csv, fig2_obj("thymus_slice1"), fig2_obj("thymus_slice2")))))

# ---- 1. raw spatial AIRR -> barcode_10x ----
read_spatial <- function(path, ts, samp) {
  airr::read_rearrangement(path) %>%
    mutate(sequence_id = sub("^([0-9]+),(.+)$", "\\2_\\1", sequence_id)) %>%
    extractSpatialIds(id = "sequence_id", spatial_id = "barcode_10x", regex = "^([ACGT]{16})_[0-9]+$") %>%
    mutate(tissue_sample = ts, sample = samp, barcode_10x = paste0(barcode_10x, "-1"))
}
sp <- bind_rows(read_spatial(kh01_bcr_db_pass, "visium_thymus_KH01", "mg_thymus_slice1"),
                read_spatial(kh02_bcr_db_pass, "visium_thymus_KH02", "mg_thymus_slice2"))
message("raw spatial sequences: ", nrow(sp))

# ---- 2. bulk/blood AIRR ----
bulk <- bind_rows(lapply(names(bulk_airr_files), function(s)
  airr::read_rearrangement(file.path(bulk_airr_dir, bulk_airr_files[[s]])) %>%
    as.data.frame() %>% mutate(tissue_sample = s, sample = s)))
message("raw bulk/blood sequences: ", nrow(bulk))

# ---- 3. pool (common cols + sample + barcode_10x) ----
drop_ids <- c("clone_id", "tissue_seq_id", "clone_subgroup", "germline_alignment_d_mask")
common <- union(setdiff(intersect(colnames(sp), colnames(bulk)), drop_ids), c("tissue_sample", "sample"))
pooled <- bind_rows(
  sp[, union(common, "barcode_10x")],
  bulk[, common] %>% mutate(barcode_10x = NA_character_))

# ---- 4. QC ----
pooled <- pooled %>%
  filter(productive) %>%
  mutate(resolved_length = str_count(sequence_alignment, "[ACGT]")) %>%
  filter(resolved_length >= 250, locus == "IGH",
         !is.na(v_call), v_call != "", !is.na(j_call), j_call != "", !is.na(junction), junction != "") %>%
  # The UMI processing (min 1 read) can leave ambiguous (non-ACGT) bases in a few
  # junctions; drop those so scoper hierarchicalClones runs in its default exact
  # mode rather than the slower IUPAC=TRUE mode. Negligible count; logged below.
  filter(!grepl("[^ACGTacgt]", junction)) %>%
  mutate(tissue_seq_id = paste0(tissue_sample, "_", sequence_id))
message("pooled sequences after QC: ", nrow(pooled)); print(table(pooled$tissue_sample))

# ---- 5. assemble the multi-sample SIRUP object (QC'd receptors, pre-clones) ----
sp1 <- readRDS(fig2_obj("thymus_slice1")); sp1$sample <- "mg_thymus_slice1"
sp2 <- readRDS(fig2_obj("thymus_slice2")); sp2$sample <- "mg_thymus_slice2"
spatial <- list(mg_thymus_slice1 = sp1, mg_thymus_slice2 = sp2)
rec_qc <- pooled %>% mutate(barcode_10x = if_else(tissue_sample %in% spatial_thymus_samples, barcode_10x, NA_character_))
for (s in ms_spatial_samples) {
  rb <- rec_qc$barcode_10x[rec_qc$sample == s & !is.na(rec_qc$barcode_10x)]
  cat(sprintf("%s: %d spatial rows, %.1f%% match Seurat barcodes\n", s, length(rb), 100 * mean(rb %in% colnames(spatial[[s]]))))
}
obj <- createSIRUP(spatial = spatial, receptors = list(BCR = as_tibble(rec_qc)),
                   spatial_id = "barcode_10x", sample_id = "sample", clone = NULL, locus = "locus",
                   image_scale = fig5_image_scale, swap_coords = fig5_swap_coords,
                   metadata = list(dataset = "mg_thymus", tissue = "thymus"), validate = TRUE)

# ---- 6. clonal clustering IN-OBJECT (updateReceptors; pooled bulk mode) ----
obj <- updateReceptors(obj, hierarchicalClones, threshold = 0.1, summarize_clones = FALSE, nproc = 8,
                       receptor_fields = list(clone = "clone_id"), slot = "BCR", validate = FALSE)
message("clones called: ", dplyr::n_distinct(getReceptors(obj, slot = "BCR")$clone_id))

# ---- 7. germlines + chimera filter IN-OBJECT ----
refs <- readIMGT(imgt_dir)
obj <- updateReceptors(obj, createGermlines, refs, id = "tissue_seq_id", nproc = 8, slot = "BCR", validate = FALSE)
obj <- updateReceptors(obj, function(r) {
  fl <- slideWindowDb(r, sequenceColumn = "sequence_alignment", germlineColumn = "germline_alignment_d_mask",
                      mutThresh = 6, windowSize = 10, nproc = 8)
  message("chimera filter: flagged ", sum(fl, na.rm = TRUE), " of ", length(fl))
  r[which(!fl), , drop = FALSE]
}, slot = "BCR", validate = FALSE)

# ---- 8. SHM IN-OBJECT ----
obj <- updateReceptors(obj, observedMutations, sequenceColumn = "sequence_alignment",
                       germlineColumn = "germline_alignment_d_mask", frequency = TRUE, combine = TRUE, nproc = 8,
                       slot = "BCR", validate = FALSE)
validateSIRUP(obj, verbose = TRUE)
saveRDS(as.data.frame(getReceptors(obj, slot = "BCR")), file.path(out_dir, "pooled_clones_from_raw.rds"))
message("kept ", nrow(getReceptors(obj, slot = "BCR")), " sequences; ", dplyr::n_distinct(getReceptors(obj, slot = "BCR")$clone_id), " clones")

# ---- 9. polygons + GC dominance ----
obj <- addPolygons(obj, polygons_path = as.list(poly_csv))
obj <- setAnalysis(obj, "gc_clonal_dominance", spatialCloneDominance(object = obj, exclude_singletons = FALSE, slot = "BCR"))
obj <- setAnalysis(obj, "gc_clonal_dominance_no_singletons", spatialCloneDominance(object = obj, exclude_singletons = TRUE, slot = "BCR"))
validateSIRUP(obj, verbose = TRUE)

# ---- anchors (per-compartment clone counts + GC region sanity checks) ----
r <- getReceptors(obj, slot = "BCR")
comp <- dplyr::case_when(
  r$tissue_sample %in% spatial_thymus_samples ~ "Spatial",
  r$tissue_sample %in% bulk_thymus_samples ~ "Bulk thymus",
  r$tissue_sample %in% blood_month0_samples ~ "Blood 0",
  r$tissue_sample %in% blood_month12_samples ~ "Blood 12", TRUE ~ "other")
cat("\n=== Anchor checks ===\n"); cat("distinct clones per compartment:\n"); print(tapply(r$clone_id, comp, dplyr::n_distinct))
rs <- as.data.frame(getAnalysis(obj, "gc_clonal_dominance")$region_spatial_ids)
cat("GC region_spatial_ids per sample:\n"); print(table(rs$sample))

saveSIRUP(obj, mg_multisample_rds)
cat("\nSaved multi-sample object to:", mg_multisample_rds, "\nDONE_BUILD\n")
