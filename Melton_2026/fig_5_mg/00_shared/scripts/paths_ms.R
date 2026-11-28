# Shared paths for the Figure 5 MG multisample workflow. Every input location is
# defined here so the pipeline is self-contained.

repo_dir <- Sys.getenv("SPATIAL_BCR_TCR_REPO", Sys.getenv("ANALYSIS_ROOT"))
if (!dir.exists(repo_dir)) repo_dir <- Sys.getenv("ANALYSIS_ROOT")
project_dir <- file.path(Sys.getenv("ANALYSIS_ROOT"), "raw_data")
if (!dir.exists(project_dir)) project_dir <- file.path(Sys.getenv("ANALYSIS_ROOT"), "raw_data")
sirup_path <- Sys.getenv("SIRUP_PATH", file.path(repo_dir, "SIRUP"))

# Reprocessed Visium objects store the hires image with corrected slice-1 orientation.
fig5_image_scale <- "hires"
fig5_swap_coords <- FALSE

fig5ms_dir <- file.path(repo_dir, "fig_5_mg")
mg_multisample_rds <- file.path(fig5ms_dir, "01_build_object", "analysis", "mg_thymus_multisample.rds")
fig5ms_analysis_dir <- function(step) {
  path <- file.path(fig5ms_dir, step, "analysis")
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  path
}

mg_sample_label <- function(sample) dplyr::case_when(
  sample %in% c("mg_thymus_slice1", "visium_thymus_KH01") ~ "Thymus slice 1",
  sample %in% c("mg_thymus_slice2", "visium_thymus_KH02") ~ "Thymus slice 2",
  TRUE ~ sample)

# Compartment definitions and spatial-sample naming.
spatial_thymus_samples <- c("visium_thymus_KH01", "visium_thymus_KH02")
bulk_thymus_samples    <- c("bulk_thymus_1", "bulk_thymus_2")
blood_month0_samples   <- c("bulk_blood_month0_1", "bulk_blood_month0_2")
blood_month12_samples  <- c("bulk_blood_month12_1", "bulk_blood_month12_2")
ms_spatial_samples <- c("mg_thymus_slice1", "mg_thymus_slice2")
ms_sample_recode   <- c(visium_thymus_KH01 = "mg_thymus_slice1", visium_thymus_KH02 = "mg_thymus_slice2")

# Raw spatial BCR AIRR (IgBLAST db-pass) for the two MG thymus slices (consensus
# ident 1.0 / freq 0.51). Resolved by pattern so the long pRESTO/Change-O file
# name is never hardcoded.
repro_output_dir <- Sys.getenv("SIRUP_REPRO_OUTPUT",
  file.path(repo_dir, "processing_thymus", "output"))
kh01_bcr_db_pass <- list.files(file.path(repro_output_dir, "kh01", "bcr"),
  pattern = "_db-pass\\.tsv$", full.names = TRUE)
kh02_bcr_db_pass <- list.files(file.path(repro_output_dir, "kh02", "bcr"),
  pattern = "_db-pass\\.tsv$", full.names = TRUE)

# Raw bulk-thymus / bulk-blood AIRR inputs (external upstream).
bulk_airr_dir <- file.path(project_dir, "bulk_bcr")
bulk_airr_files <- c(bulk_thymus_1 = "17_formatted_airr.tsv", bulk_thymus_2 = "45_formatted_airr.tsv",
                     bulk_blood_month0_1 = "21_formatted_airr.tsv", bulk_blood_month0_2 = "25_formatted_airr.tsv",
                     bulk_blood_month12_1 = "23_formatted_airr.tsv", bulk_blood_month12_2 = "33_formatted_airr.tsv")
imgt_dir <- Sys.getenv("SIRUP_IMGT_DIR", unset = path.expand(file.path(Sys.getenv("ANALYSIS_ROOT"), "raw_data/imgt_germlines/human/vdj")))

# fig_2_gex GEX inputs: reprocessed Visium Seurat objects + GC polygon vertex
# CSVs. `s` is the fig2 sample id ("thymus_slice1"/"thymus_slice2"). The thymus
# Seurats come from 00_processing/objects, which hold the brightened H&E image.
fig2_seurat <- function(s) file.path(repo_dir,
  "fig_2_gex/00_processing/objects", paste0(s, "_processed_seurat.rds"))
fig2_gc_polygons_csv <- c(
  mg_thymus_slice1 = file.path(repo_dir, "fig_2_gex/01_build_objects/inputs/gc_polygons/mg_thymus_slice1/mg_thymus_slice1_gc_polygons_vertices.csv"),
  mg_thymus_slice2 = file.path(repo_dir, "fig_2_gex/01_build_objects/inputs/gc_polygons/mg_thymus_slice2/mg_thymus_slice2_gc_polygons_vertices.csv"))

# Minimal thymus GEX manifest for steps that pseudobulk the Visium data.
ms_gex_manifest <- data.frame(
  sample = c("thymus_slice1", "thymus_slice2"),
  slide  = c("mg_thymus_slice1", "mg_thymus_slice2"),
  label  = c("Thymus slice 1", "Thymus slice 2"),
  object_path  = c(fig2_seurat("thymus_slice1"), fig2_seurat("thymus_slice2")),
  polygon_path = unname(fig2_gc_polygons_csv[c("mg_thymus_slice1", "mg_thymus_slice2")]),
  image_scale  = fig5_image_scale, swap_coords = fig5_swap_coords, stringsAsFactors = FALSE)
