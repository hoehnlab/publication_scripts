#!/usr/bin/env Rscript

# GC clonal dominance on the two MULTI-SAMPLE objects. spatialCloneDominance()
# runs once per object and handles all of that object's sections internally
# (composite (sample, spatial_id) keys); outputs are tagged by section. Saves the
# dominance-annotated object for the SHM step and per-object dominance CSVs.

suppressPackageStartupMessages({ library(dplyr); library(data.table) })

paths_file <- Sys.getenv("MS_FIG3_PATHS",
  file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R"))
if (!file.exists(paths_file)) paths_file <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R")
source(paths_file)
if (identical(Sys.getenv("SIRUP_INSTALLED", ""), "1")) library(SIRUP) else devtools::load_all(sirup_path, quiet = TRUE)
set.seed(74727L)  # reproducibility seed (SIRUP)

run_one <- function(obj_rds, universe) {
  message("\n=== dominance: ", universe, " ===")
  obj <- readSIRUP(obj_rds)
  dom    <- spatialCloneDominance(obj, slot = "bcr", locus_val = "IGH", image_scale = image_scale,
                                  swap_coords = swap_coords, exclude_singletons = FALSE)
  dom_ns <- spatialCloneDominance(obj, slot = "bcr", locus_val = "IGH", image_scale = image_scale,
                                  swap_coords = swap_coords, exclude_singletons = TRUE)
  obj <- setAnalysis(obj, "gc_clonal_dominance", dom)
  obj <- setAnalysis(obj, "gc_clonal_dominance_no_singletons", dom_ns)

  message("  dominance table cols: ", paste(names(dom$dominance), collapse = ", "))
  message("  region_receptors cols: ", paste(names(dom$region_receptors), collapse = ", "))
  message("  clone rows: ", nrow(dom$dominance), " | polygons: ",
          length(unique(as.character(dom$polygons$polygon))))

  fwrite(dom$dominance, file.path(dominance_dir, paste0(universe, "_gc_clonal_dominance.csv")))
  fwrite(dom_ns$dominance, file.path(dominance_dir, paste0(universe, "_gc_clonal_dominance_no_singletons.csv")))
  fwrite(dom$region_receptors, file.path(dominance_dir, paste0(universe, "_gc_region_receptors.csv")))
  if (!is.null(dom$region_spatial_ids))
    fwrite(dom$region_spatial_ids, file.path(dominance_dir, paste0(universe, "_gc_region_spatial_ids.csv")))

  out <- file.path(dominance_dir, paste0(universe, "_sirup_dominance.rds"))
  saveSIRUP(obj, out)
  message("  saved: ", out)
  invisible(obj)
}

run_one(thymus_object_rds, "thymus")
run_one(tonsil_object_rds, "tonsil")
message("\nDone multi-sample dominance.")
