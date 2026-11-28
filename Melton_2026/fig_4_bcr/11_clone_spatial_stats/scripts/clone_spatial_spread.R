#!/usr/bin/env Rscript

# Clonal spread (panel f): the physical dispersion of a clone's spots within one
# SECTION. MULTI-SAMPLE, SIRUP-native via spatialCloneSpread(), which computes
# per-(sample, clone) pairwise spot distances directly from the object.
#
# spatialCloneSpread() returns, per (sample, clone): n_spatial_ids (distinct spots),
# mean_pairwise_distance, max_pairwise_distance -- all confined within a section
# (it keys coordinates by the composite (sample, spatial_id)). The MAX is the
# native spread; the MEAN is over a clone's DISTINCT SPOTS. Normalization uses each
# section's own diagonal from spatialCoordinateExtents(by = "sample").

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

paths_file <- Sys.getenv("MS_FIG3_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R"))
if (!file.exists(paths_file)) paths_file <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R")
source(paths_file)
if (identical(Sys.getenv("SIRUP_INSTALLED", ""), "1")) library(SIRUP) else devtools::load_all(sirup_path, quiet = TRUE)
set.seed(74727L)  # reproducibility seed (SIRUP)

output_dir <- clone_stats_dir

objects <- list(
  thymus = list(rds = thymus_object_rds, tissue = "thymus"),
  tonsil = list(rds = tonsil_object_rds, tissue = "tonsil")
)

spread_rows <- list()
for (nm in names(objects)) {
  tissue_name <- objects[[nm]]$tissue
  message("Clonal spread object: ", nm)
  sirup_object <- readSIRUP(objects[[nm]]$rds)

  spread <- spatialCloneSpread(sirup_object, slot = "bcr", image_scale = image_scale,
                               swap_coords = swap_coords, min_spatial_ids = 2L)
  if (nrow(spread) == 0L) next

  # Per-section diagonal for normalization (each section's own plane).
  ext <- spatialCoordinateExtents(sirup_object, by = "sample",
                                  image_scale = image_scale, swap_coords = swap_coords)
  diag_by_sample <- setNames(ext$diagonal, ext$sample)

  spread <- spread %>%
    mutate(
      tissue = tissue_name,
      n_spatial_ids = n_spatial_ids,
      spread_native = max_pairwise_distance,
      mean_native = mean_pairwise_distance,
      section_diagonal = unname(diag_by_sample[sample]),
      spread_normalized = spread_native / section_diagonal,
      mean_normalized = mean_native / section_diagonal
    ) %>%
    select(tissue, sample, clone_id, n_spatial_ids,
           spread_native, spread_normalized, mean_native, mean_normalized)

  sirup_object <- setAnalysis(sirup_object, "clone_spatial_spread", spread)
  saveSIRUP(sirup_object, file.path(output_dir, paste0(nm, "_sirup_clone_spread.rds")))
  spread_rows[[nm]] <- spread
}

clone_spread <- bind_rows(spread_rows)
write_tsv(clone_spread, file.path(output_dir, "clone_spatial_spread.tsv"))
message("Wrote clonal spread for ", nrow(clone_spread), " (sample, clone) units to ", output_dir)
