#!/usr/bin/env Rscript

# Step 02 (MULTI-SAMPLE, SIRUP-native): combine the step-01 BCR base object and
# the TCR object into ONE SIRUP object with two receptor slots (bcr, tcr), add
# the GC polygons, and save the analysis-ready multi-sample object.
#
# BCR clones live in the step-01 base object; TCR clones live in the TCR object
# (build_tcr_multisample_objects.R). Here we put both receptor tables into one
# object as named slots (receptors = list(bcr = ..., tcr = ...)), then add the
# section GC polygons with the named-path addPolygons so each section's polygons
# land only on their own section (IDs namespaced "<sample>::<id>"). Polygons are
# tagged on BOTH slots. The standalone *_tcr_multisample_sirup.rds is removed once
# merged -- the combined object is the single source for BCR (slot "bcr") and TCR
# (slot "tcr").

suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(Seurat) })

paths_file <- Sys.getenv("MS_FIG3_PATHS",
  file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R"))
if (!file.exists(paths_file)) paths_file <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R")
source(paths_file)
if (identical(Sys.getenv("SIRUP_INSTALLED", ""), "1")) library(SIRUP) else devtools::load_all(sirup_path, quiet = TRUE)
set.seed(74727L)  # reproducibility seed (SIRUP)

# Drop any existing polygon columns so createSIRUP re-tags consistently from the CSVs.
strip_poly <- function(d) d[, !grepl("^polygon", names(d)), drop = FALSE]

combine_and_save <- function(bcr_base_rds, tcr_rds, specs, out_rds, tissue) {
  message("\n=== ", tissue, " combined (bcr + tcr) object ===")
  bo <- readSIRUP(bcr_base_rds)   # BCR clones, no polygons (step 01)
  to <- readSIRUP(tcr_rds)        # TCR clones (build_tcr_multisample_objects.R)

  poly_csv <- setNames(specs$polygon_path, specs$dataset)
  stopifnot(all(file.exists(poly_csv)))

  obj <- createSIRUP(
    spatial   = getSpatial(bo),
    receptors = list(bcr = strip_poly(getReceptors(bo)),
                     tcr = strip_poly(getReceptors(to))),
    spatial_id = "barcode_10x", sample_id = "sample", clone = "clone_id",
    locus = "locus", count = "consensus_count",
    image_scale = image_scale, swap_coords = swap_coords,
    polygons_path = poly_csv,
    metadata = list(universe = tissue))

  rb <- getReceptors(obj, slot = "bcr"); rt <- getReceptors(obj, slot = "tcr")
  message("  slots: ", paste(receptorSlots(obj), collapse = ", "),
          " | polygons: ", nrow(getPolygons(obj)))
  message("  bcr: ", nrow(rb), " receptors, ", sum(!is.na(rb$polygon_id)), " in a GC",
          " | tcr: ", nrow(rt), " receptors, ", sum(!is.na(rt$polygon_id)), " in a GC")

  # Sanity overlay (polygons on sections); uses the bcr slot for receptor dots.
  overlay <- plotSpatialPolygons(obj, label = TRUE, combine_sample_plots = TRUE)
  ggsave(file.path(objects_dir, paste0(tissue, "_gc_polygons_overlay.png")),
         overlay, width = 10, height = 6, dpi = 200)

  saveSIRUP(obj, out_rds)
  message("  saved: ", out_rds)
  if (file.exists(tcr_rds)) { file.remove(tcr_rds); message("  removed standalone TCR object: ", tcr_rds) }
  invisible(obj)
}

thymus_tcr_rds <- file.path(objects_dir, "thymus_tcr_multisample_sirup.rds")
tonsil_tcr_rds <- file.path(objects_dir, "tonsil_tcr_multisample_sirup.rds")

combine_and_save(thymus_base_rds, thymus_tcr_rds, thymus_specs, thymus_object_rds, "thymus")
combine_and_save(tonsil_base_rds, tonsil_tcr_rds, tonsil_specs, tonsil_object_rds, "tonsil")
message("\nDone step 02: combined bcr+tcr multi-sample objects (slots bcr, tcr).")
