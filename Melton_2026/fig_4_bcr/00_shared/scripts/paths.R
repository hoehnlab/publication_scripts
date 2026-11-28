# Shared paths for the BCR multi-sample pipeline.
# Uses SIRUP's multi-sample object: one object holding the TWO thymus slices and
# one object holding the SIX tonsil sections (not one cross-tissue object --
# thymus and tonsil are separate clone universes/tissues). Each object has
# `spatial` = a named list of Seurats keyed by the receptor `sample` field, one
# combined AIRR table, and globally-unique, sample-tagged polygons.
#
# The tonsil side reads the public Engblom table (processing_tonsil). The thymus
# side reads processing_thymus. The GEX Seurats and GC polygons come from fig_2_gex,
# and the IMGT germlines from raw_data/imgt_germlines/human/vdj.

repo_dir <- Sys.getenv("SPATIAL_BCR_TCR_REPO", Sys.getenv("ANALYSIS_ROOT"))
if (!dir.exists(repo_dir)) repo_dir <- Sys.getenv("ANALYSIS_ROOT")
sirup_path <- Sys.getenv("SIRUP_PATH", file.path(repo_dir, "SIRUP"))

ms_dir <- file.path(repo_dir, "fig_4_bcr")
# inputs/ holds the section Seurats (symlinks to fig_2_gex/00_processing).
inputs_dir <- file.path(repo_dir, "fig_4_bcr", "inputs")

# Consensus tables. Thymus = processing_thymus; tonsil = processing_tonsil (public data). Step
# 01 (BCR) and the TCR builder read these, prepare the receptor table, then
# build clones inside the SIRUP object.
thymus_repro_output_dir <- Sys.getenv("SIRUP_THYMUS_REPRO_OUTPUT",
  file.path(repo_dir, "processing_thymus", "output"))
tonsil_repro_output_dir <- Sys.getenv("SIRUP_TONSIL_REPRO_OUTPUT",
  file.path(repo_dir, "processing_tonsil", "output"))
# Back-compat alias for any script that still names repro_output_dir (thymus root).
repro_output_dir <- thymus_repro_output_dir

tonsil_bcr_db_pass <- list.files(file.path(tonsil_repro_output_dir, "tonsil_public", "bcr"),
  pattern = "_db-pass\\.tsv$", full.names = TRUE)
kh01_bcr_db_pass <- list.files(file.path(thymus_repro_output_dir, "kh01", "bcr"),
  pattern = "_db-pass\\.tsv$", full.names = TRUE)
kh02_bcr_db_pass <- list.files(file.path(thymus_repro_output_dir, "kh02", "bcr"),
  pattern = "_db-pass\\.tsv$", full.names = TRUE)
# TCR consensus paths (public tonsil + RAD thymus); the TCR builder reads these.
tonsil_tcr_db_pass <- list.files(file.path(tonsil_repro_output_dir, "tonsil_public", "tcr"),
  pattern = "_db-pass\\.tsv$", full.names = TRUE)
kh01_tcr_db_pass <- list.files(file.path(thymus_repro_output_dir, "kh01", "tcr"),
  pattern = "_db-pass\\.tsv$", full.names = TRUE)
kh02_tcr_db_pass <- list.files(file.path(thymus_repro_output_dir, "kh02", "tcr"),
  pattern = "_db-pass\\.tsv$", full.names = TRUE)
# IMGT germline references for in-object createGermlines (dowser::readIMGT).
imgt_path <- Sys.getenv("SIRUP_IMGT_PATH", file.path(repo_dir, "raw_data", "imgt_germlines", "human", "vdj"))

# GEX Seurat objects: inputs/processed_objects, a symlink farm that points all eight
# sections at the Seurat objects from fig_2_gex/00_processing.
fig2_objects_dir <- file.path(ms_dir, "inputs", "processed_objects")
fig2_polygon_dir <- file.path(repo_dir, "fig_2_gex", "01_build_objects", "inputs", "gc_polygons")
ms_analysis_dir <- function(step) {
  p <- file.path(ms_dir, step, "analysis"); dir.create(p, recursive = TRUE, showWarnings = FALSE); p
}

image_scale <- "hires"
swap_coords <- FALSE
polygon_feature <- "AICDA"

# Per-object sample specs: dataset (= spatial-list key = receptor `sample` value),
# tissue, clone_source (tissue_sample value in the pooled clone table), the fig2
# Seurat file, and the fig2 polygon vertex CSV.
sample_specs <- tibble::tribble(
  ~dataset,                    ~tissue,  ~clone_source,        ~fig2_sample,    ~polygon_rel,
  "mg_thymus_slice1",          "Thymus", "visium_thymus_KH01", "thymus_slice1", "mg_thymus_slice1/mg_thymus_slice1_gc_polygons_vertices.csv",
  "mg_thymus_slice2",          "Thymus", "visium_thymus_KH02", "thymus_slice2", "mg_thymus_slice2/mg_thymus_slice2_gc_polygons_vertices.csv",
  "engblom_tonsil_section_12", "Tonsil", "tonsil_12",          "tonsil_12",     "engblom_tonsil_section_12/engblom_tonsil_section_12_gc_polygons_vertices_native_imagecoords.csv",
  "engblom_tonsil_section_16", "Tonsil", "tonsil_16",          "tonsil_16",     "engblom_tonsil_section_16/engblom_tonsil_section_16_gc_polygons_vertices_native_imagecoords.csv",
  "engblom_tonsil_section_17", "Tonsil", "tonsil_17",          "tonsil_17",     "engblom_tonsil_section_17/engblom_tonsil_section_17_gc_polygons_vertices_native_imagecoords.csv",
  "engblom_tonsil_section_21", "Tonsil", "tonsil_21",          "tonsil_21",     "engblom_tonsil_section_21/engblom_tonsil_section_21_gc_polygons_vertices_native_imagecoords.csv",
  "engblom_tonsil_section_31", "Tonsil", "tonsil_31",          "tonsil_31",     "engblom_tonsil_section_31/engblom_tonsil_section_31_gc_polygons_vertices_native_imagecoords.csv",
  "engblom_tonsil_section_32", "Tonsil", "tonsil_32",          "tonsil_32",     "engblom_tonsil_section_32/engblom_tonsil_section_32_gc_polygons_vertices_native_imagecoords.csv"
) %>%
  dplyr::mutate(spatial_path = file.path(fig2_objects_dir, paste0(fig2_sample, "_processed_seurat.rds")),
                polygon_path = file.path(fig2_polygon_dir, polygon_rel))

thymus_specs <- sample_specs[sample_specs$tissue == "Thymus", ]
tonsil_specs <- sample_specs[sample_specs$tissue == "Tonsil", ]

bcr_sample_label <- function(sample) {
  dplyr::case_when(
    sample == "mg_thymus_slice1" ~ "Thymus 1",
    sample == "mg_thymus_slice2" ~ "Thymus 2",
    grepl("tonsil|section_", sample, ignore.case = TRUE) ~ paste("Tonsil", sub(".*section_", "", sample)),
    TRUE ~ sample
  )
}

# Output dirs (per step).
clone_building_dir <- ms_analysis_dir("01_clone_building")
objects_dir <- ms_analysis_dir("02_build_sirup_objects")
dominance_dir <- ms_analysis_dir("03_gc_dominance")
gc_metrics_dir <- ms_analysis_dir("04_gc_metrics")
shm_dir <- ms_analysis_dir("05_shm")
baseline_dir <- ms_analysis_dir("06_baseline_selection")
baseline_by_gc_dir <- file.path(baseline_dir, "by_gc"); dir.create(baseline_by_gc_dir, recursive = TRUE, showWarnings = FALSE)
tree_building_dir <- ms_analysis_dir("07_tree_building")
patristic_dir <- ms_analysis_dir("08_patristic_distance")
tree_shape_dir <- ms_analysis_dir("09_tree_shape")
tree_spatial_dir <- ms_analysis_dir("10_tree_spatial")
clone_stats_dir <- ms_analysis_dir("11_clone_spatial_stats")
multi_gc_dir <- ms_analysis_dir("12_multi_gc_clones")
vgene_dir <- ms_analysis_dir("supp_04_v_gene_usage")
isotype_dir <- ms_analysis_dir("13_c_call_isotype")

# Figure composition workspace (scripts in subfigures/scripts; panels + composed
# sheet in subfigures/analysis).
new_subfigure_dir <- file.path(ms_dir, "subfigures")
dir.create(file.path(new_subfigure_dir, "analysis"), recursive = TRUE, showWarnings = FALSE)

# Base objects produced by step 01 (spatial + in-object clones, no polygons yet).
thymus_base_rds <- file.path(clone_building_dir, "thymus_base_sirup.rds")
tonsil_base_rds <- file.path(clone_building_dir, "tonsil_base_sirup.rds")

# The two multi-sample objects produced by step 02 (polygons added).
thymus_object_rds <- file.path(objects_dir, "thymus_multisample_sirup.rds")
tonsil_object_rds <- file.path(objects_dir, "tonsil_multisample_sirup.rds")
