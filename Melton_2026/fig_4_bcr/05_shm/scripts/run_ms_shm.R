#!/usr/bin/env Rscript

# Per-sequence SHM on the two multi-sample objects.
#
# updateReceptors(observedMutations) adds mu_freq to each object's combined AIRR
# table (sequence-level, no coords). The per-GC SHM summary (n_sequences /
# mean_shm / max_shm) is computed through the object with polygonReceptorSummary(
# summary_columns = "mu_freq", ...), which emits one row per GC in the SIRUP
# polygon table (empty GCs get count 0 and mean/max NA).
#
# Writes:
#   * <tissue>_sirup_shm.rds        -- SHM-annotated object (steps 06, 07, trees)
#   * <tissue>_gc_shm.tsv           -- per-GC SHM table (step 06 reads this)
#   * clones_<tissue>_..._with_shm.{rds,tsv}  -- pooled with-SHM receptor table (step 08)

suppressPackageStartupMessages({
  library(dplyr)
  library(tibble)
  library(data.table)
  library(alakazam)
  library(shazam)
})

paths_file <- Sys.getenv("MS_FIG3_PATHS",
  file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R"))
if (!file.exists(paths_file)) paths_file <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R")
source(paths_file)
if (identical(Sys.getenv("SIRUP_INSTALLED", ""), "1")) library(SIRUP) else devtools::load_all(sirup_path, quiet = TRUE)
set.seed(74727L)  # reproducibility seed (SIRUP)

run_one <- function(dom_rds, tissue, with_shm_name) {
  message("\n=== SHM: ", tissue, " ===")
  sirup <- readSIRUP(file.path(dominance_dir, dom_rds))

  # Add mu_freq to the combined receptor table.
  sirup <- updateReceptors(sirup, observedMutations,
    sequenceColumn = "sequence_alignment", germlineColumn = "germline_alignment",
    regionDefinition = NULL, frequency = TRUE, combine = TRUE, nproc = 8, slot = "bcr")

  # Per-GC SHM summary through the object. count_mu_freq = sum(!is.na(mu_freq));
  # mean_mu_freq / max_mu_freq drop NA and return NA for empty/all-NA GCs.
  sirup <- polygonReceptorSummary(sirup, polygon_id = "polygon_id", clone = "clone_id",
    spatial_id = "barcode_10x",
    summary_columns = c("mu_freq", "mu_freq", "mu_freq"),
    summary_operations = c("count", "mean", "max"),
    analysis_name = "gc_shm_summary", slot = "bcr")
  gc_shm <- getAnalysis(sirup, "gc_shm_summary") %>%
    transmute(polygon_id = as.character(polygon_id),
              polygon = polygon_id,
              n_sequences = as.integer(count_mu_freq),
              mean_shm = mean_mu_freq,
              max_shm = max_mu_freq)
  sirup <- setAnalysis(sirup, "gc_shm", gc_shm)

  rec <- getReceptors(sirup, slot = "bcr") %>% as.data.frame()

  saveSIRUP(sirup, file.path(shm_dir, paste0(tissue, "_sirup_shm.rds")))
  write.table(gc_shm, file.path(shm_dir, paste0(tissue, "_gc_shm.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  # Flat with-SHM receptor table for downstream steps (step 08 BASELINe and the
  # isotype step read this pooled table directly).
  saveRDS(rec, file.path(shm_dir, with_shm_name))
  write.table(rec, file.path(shm_dir, sub("\\.rds$", ".tsv", with_shm_name)),
              sep = "\t", quote = FALSE, row.names = FALSE)

  message("  seqs: ", nrow(rec), " | with mu_freq: ", sum(!is.na(rec$mu_freq)),
          " | GC-resident: ", sum(!is.na(rec$polygon_id) & rec$polygon_id != ""),
          " | median mu_freq: ", round(median(rec$mu_freq, na.rm = TRUE), 4))
  invisible(rec)
}

run_one("thymus_sirup_dominance.rds", "thymus", "clones_thymus_spatial_only_igh_with_shm.rds")
run_one("tonsil_sirup_dominance.rds", "tonsil", "clones_tonsil_all_sections_igh_with_shm.rds")
message("\nDone multi-sample SHM.")
