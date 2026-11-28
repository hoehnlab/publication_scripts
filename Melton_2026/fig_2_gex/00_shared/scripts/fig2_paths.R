# Shared paths + config for the Figure 2 GEX analysis.
#
# Everything runs through TWO multi-sample SIRUP objects:
#   thymus.sirup.rds  = thymus_slice1, thymus_slice2, yasumizu_hp_1_1, yasumizu_hp_2_1
#                       (+ combined thymus IGH AIRR; only the 2 MG slices match)
#   tonsil.sirup.rds  = tonsil_12/16/17/21/31/32, badosa_bcll_2_t, badosa_bcll_14_t
#                       (+ combined tonsil IGH AIRR; only the 6 Engblom sections match)
#
# The sample manifest, cell-type palettes, hallmark_ifna, etc. come from the
# companion fig2_gex_paths.R in this directory.

repo_dir <- Sys.getenv("SPATIAL_BCR_TCR_REPO", Sys.getenv("ANALYSIS_ROOT"))
if (!dir.exists(repo_dir)) repo_dir <- Sys.getenv("ANALYSIS_ROOT")

# Sample manifest + constants + output-dir helpers.
fig2_gex_paths_file <- file.path(repo_dir, "fig_2_gex", "00_shared", "scripts", "fig2_gex_paths.R")
source(fig2_gex_paths_file)

sirup_path <- Sys.getenv("SIRUP_PATH", file.path(repo_dir, "SIRUP"))
fig2_dir <- file.path(repo_dir, "fig_2_gex")

# Return (and create) the analysis output dir for a numbered step.
fig2_analysis_dir <- function(step) {
  path <- file.path(fig2_dir, step, "analysis")
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  path
}

# Load SIRUP. By default, load_all the SIRUP working tree so the multi-sample code
# is available even when not installed; set SIRUP_INSTALLED=1 to use the installed
# package instead.
load_sirup <- function() {
  if (identical(Sys.getenv("SIRUP_INSTALLED"), "1")) {
    suppressPackageStartupMessages(library(SIRUP))
  } else {
    suppressPackageStartupMessages(devtools::load_all(sirup_path, quiet = TRUE))
  }
}

# --- object grouping: which sections go in which object --------------------
# Thymus object = all Thymus sections; Tonsil object = all Tonsil sections.
gex_sample_manifest$object_group <- ifelse(gex_sample_manifest$tissue == "Thymus", "thymus", "tonsil")

fig2_sections <- function(group) {
  gex_sample_manifest$sample[gex_sample_manifest$object_group == group]
}

# --- object output paths ---------------------------------------------------
fig2_objects_dir <- file.path(fig2_dir, "01_build_objects", "objects")
dir.create(fig2_objects_dir, recursive = TRUE, showWarnings = FALSE)
fig2_object_path <- function(group) file.path(fig2_objects_dir, paste0(group, ".sirup.rds"))

load_fig2_object <- function(group) {
  load_sirup()
  readSIRUP(fig2_object_path(group))
}

# --- combined AIRR tables + sample-value rename (AIRR name -> fig2 id) ------
# BCRs come from the UMI-based fig_4_bcr step-01 base SIRUP objects, which
# carry the in-object, clone-processed IGH receptors. build_fig2_objects.R reads
# these with getReceptors() (they are SIRUP objects, not flat clone tables).
# Receptors key by their own sample names; we rename those to the fig2 manifest
# ids so the WHOLE object + every downstream file join use one consistent naming.
fig2_airr <- list(
  thymus = list(
    path = file.path(repo_dir, "fig_4_bcr", "01_clone_building", "analysis",
                     "thymus_base_sirup.rds"),
    rename = c(mg_thymus_slice1 = "thymus_slice1", mg_thymus_slice2 = "thymus_slice2")
  ),
  tonsil = list(
    path = file.path(repo_dir, "fig_4_bcr", "01_clone_building", "analysis",
                     "tonsil_base_sirup.rds"),
    rename = c(engblom_tonsil_section_12 = "tonsil_12", engblom_tonsil_section_16 = "tonsil_16",
               engblom_tonsil_section_17 = "tonsil_17", engblom_tonsil_section_21 = "tonsil_21",
               engblom_tonsil_section_31 = "tonsil_31", engblom_tonsil_section_32 = "tonsil_32")
  )
)

# --- per-spot metadata baked into each section's Seurat (object self-contained)
# slide feeds gc_id / the pseudobulk id / the limma blocking factor; donor is
# carried for provenance.
fig2_slide_by_sample <- c(
  thymus_slice1 = "mg_thymus_slice1", thymus_slice2 = "mg_thymus_slice2",
  tonsil_12 = "engblom_tonsil_12", tonsil_16 = "engblom_tonsil_16",
  tonsil_17 = "engblom_tonsil_17", tonsil_21 = "engblom_tonsil_21",
  tonsil_31 = "engblom_tonsil_31", tonsil_32 = "engblom_tonsil_32",
  yasumizu_hp_1_1 = "yasumizu_hp_1_1", yasumizu_hp_2_1 = "yasumizu_hp_2_1",
  badosa_bcll_2_t = "badosa_bcll_2_t", badosa_bcll_14_t = "badosa_bcll_14_t"
)
fig2_donor_by_sample <- c(
  thymus_slice1 = "51T002", thymus_slice2 = "51T002",
  tonsil_12 = "Tonsil2", tonsil_16 = "Tonsil2", tonsil_17 = "Tonsil2",
  tonsil_21 = "Tonsil2", tonsil_31 = "Tonsil2", tonsil_32 = "Tonsil2",
  yasumizu_hp_1_1 = "HP_1", yasumizu_hp_2_1 = "HP_2",
  badosa_bcll_2_t = "BCLL-2-T", badosa_bcll_14_t = "BCLL-14-T"
)

# --- thymus medulla / cortex polygon config (thymus object only) -----------
# GC > medulla > cortex precedence is applied downstream (setdiff), NOT by SIRUP's
# smallest-area primary polygon_id. The medulla/cortex (lobule) polygon vertices
# are vendored into this workflow (01_build_objects/inputs/thymus_region_polygons)
# so the thymus object build is self-contained.
region_poly_root <- file.path(fig2_gex_dir, "01_build_objects", "inputs", "thymus_region_polygons")
fig2_thy_region_cfg <- list(
  thymus_slice1 = list(
    medulla = "kh01/kh01_medulla_polygons.csv",
    cortex  = c("kh01/kh01_lobules_polygons.csv", "kh01/kh01_lobules_polygons_2.csv")
  ),
  thymus_slice2 = list(
    medulla = c("kh02/kh02_new_medulla_polygons.csv", "kh02/kh02_new_medulla_2_polygons.csv",
                "kh02/kh02_new_medulla_3_polygons.csv"),
    cortex  = c("kh02/kh02_new_lobule_polygons.csv", "kh02/kh02_new_lobule_2_polygons.csv",
                "kh02/kh02_new_lobule_3_polygons.csv")
  )
)

# --- region membership from stored polygon_<ID> logical columns ------------
# A built object stores, per section's meta.data, a logical column per polygon
# named "polygon_<polygon_id>" (polygon_id may be "<sample>::<region>_<k>_<id>").
# Region type is encoded in the id prefix we assign at build time: gc_ / medulla_ /
# cortex_ . This helper returns, for ONE section's Seurat meta.data, a character
# vector of region labels per spot applying GC > medulla > cortex precedence.
fig2_region_labels <- function(meta) {
  cols <- grep("^polygon_", colnames(meta), value = TRUE)
  any_true <- function(pattern) {
    hit <- cols[grepl(pattern, cols)]
    if (length(hit) == 0L) return(rep(FALSE, nrow(meta)))
    Reduce(`|`, lapply(hit, function(cc) {
      v <- meta[[cc]]; !is.na(v) & as.logical(v)
    }))
  }
  is_gc      <- any_true("gc_")
  is_medulla <- any_true("medulla_")
  is_cortex  <- any_true("cortex_")
  out <- rep(NA_character_, nrow(meta))
  out[is_cortex]  <- "cortex"                      # lowest precedence first
  out[is_medulla] <- "medulla"                     # medulla over cortex
  out[is_gc]      <- "gc"                           # GC over all
  out
}
