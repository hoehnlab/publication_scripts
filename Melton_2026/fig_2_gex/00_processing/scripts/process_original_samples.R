#!/usr/bin/env Rscript

# Figure 2 GEX, step 00 (processing seurat data).
#
#
# NOTE (section 21 vs 22): fig2 labels one tonsil section "21" (tonsil_21,
# polygon files ..._section_21...), but the Engblom Zenodo metadata calls the
# same physical capture area (V10T03-277_B1) "section 22" (TonsilZ_section22).
# The V10T03 -> section map below comes from
#   .../5_spatial_GEX/spaceranger_output/Tonsil_Visium_samples.xlsx


library(Seurat)
library(SeuratWrappers)

fig2_paths <- Sys.getenv("FIG2_GEX_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_gex_paths.R"))
if (!file.exists(fig2_paths)) {
  fig2_paths <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_gex_paths.R")
}
source(fig2_paths)

if (identical(Sys.getenv("SIRUP_INSTALLED"), "1")) {
  library(SIRUP)
} else {
  devtools::load_all(sirup_path, quiet = TRUE)
}

# -----------------------------------------------------------------------------
# Processing settings (shared across all sections; identical to step 01 additional)
# -----------------------------------------------------------------------------

number_variable_features <- 2000L
number_pcs <- 30L
cluster_resolution <- 0.8
set.seed(20260717)

# -----------------------------------------------------------------------------
# Per-section config. Input `outs/` dir, count h5, and per-section metadata are
# not in the manifest, so they live here; the OUTPUT .rds path is pulled from the
# manifest so it always matches the rows other steps read.
#
# `input_rel` is the spaceranger `outs/` directory (relative to project_dir): it
# holds the count h5 and a `spatial/` subdir with the tissue image, scalefactors,
# and tissue_positions[_list].csv.
# -----------------------------------------------------------------------------

process_config <- tibble::tribble(
  ~sample,          ~slice,          ~donor_id,  ~tissue,             ~study,     ~visium_id,      ~count_h5,                        ~input_rel,
  "thymus_slice1",  "thymus_slice1", "51T002",   "ectopic_thymic_gc", "This study",    "51T002-M5_manual_align", "filtered_feature_bc_matrix.h5",  "mg_thymus_visium/slice1/outs",
  "thymus_slice2",  "thymus_slice2", "51T002",   "ectopic_thymic_gc", "This study",    "51T002-M5b",    "filtered_feature_bc_matrix.h5",  "mg_thymus_visium/slice2/outs",
  "tonsil_12",      "tonsil_12",     "TonsilZ",  "tonsil_gc",         "Engblom",  "V10T03-276_C1", "raw_feature_bc_matrix.h5",       "engblom_tonsil/spatial_gex/V10T03-276_C1/outs",
  "tonsil_16",      "tonsil_16",     "TonsilZ",  "tonsil_gc",         "Engblom",  "V10T03-276_D1", "raw_feature_bc_matrix.h5",       "engblom_tonsil/spatial_gex/V10T03-276_D1/outs",
  "tonsil_17",      "tonsil_17",     "TonsilZ",  "tonsil_gc",         "Engblom",  "V10T03-277_A1", "raw_feature_bc_matrix.h5",       "engblom_tonsil/spatial_gex/V10T03-277_A1/outs",
  "tonsil_21",      "tonsil_21",     "TonsilZ",  "tonsil_gc",         "Engblom",  "V10T03-277_B1", "raw_feature_bc_matrix.h5",       "engblom_tonsil/spatial_gex/V10T03-277_B1/outs",
  "tonsil_31",      "tonsil_31",     "TonsilZ",  "tonsil_gc",         "Engblom",  "V10T03-277_C1", "raw_feature_bc_matrix.h5",       "engblom_tonsil/spatial_gex/V10T03-277_C1/outs",
  "tonsil_32",      "tonsil_32",     "TonsilZ",  "tonsil_gc",         "Engblom",  "V10T03-277_D1", "raw_feature_bc_matrix.h5",       "engblom_tonsil/spatial_gex/V10T03-277_D1/outs"
)
process_config$input_dir <- file.path(project_dir, process_config$input_rel)
process_config$output_path <- gex_sample_manifest$object_path[
  match(process_config$sample, gex_sample_manifest$sample)
]
stopifnot(!anyNA(process_config$output_path))

# Optional subset: FIG2_PROCESS_SAMPLES="thymus_slice1,thymus_slice2" re-processes
# only those sections (used to rebuild the MG-thymus objects with the brighter
# H&E image without touching the tonsil objects).
sel <- Sys.getenv("FIG2_PROCESS_SAMPLES", "")
if (nzchar(sel)) {
  keep <- process_config$sample %in% trimws(strsplit(sel, ",")[[1]])
  process_config <- process_config[keep, , drop = FALSE]
  message("Subset to: ", paste(process_config$sample, collapse = ", "))
}

for (i in seq_len(nrow(process_config))) {
  spec <- process_config[i, ]
  message("Processing ", spec$study, " ", spec$sample, " (", spec$visium_id, ")")

  # Image + counts. Both thymus and tonsil keep the tissue image, scalefactors,
  # and tissue positions in `outs/spatial`; the count h5 is at the outs root.
  # The MG-thymus sections use the brightness-enhanced hires H&E
  # (tissue_hires_image_brighter.png, identical dimensions/scalefactors to the
  # standard hires); the Engblom tonsil sections keep the standard hires image.
  image_name <- if (identical(spec$study, "This study")) {
    "tissue_hires_image_brighter.png"
  } else {
    "tissue_hires_image.png"
  }
  tissue_image <- Read10X_Image(
    image.dir = file.path(spec$input_dir, "spatial"),
    image.name = image_name,
    filter.matrix = TRUE
  )
  spatial_object <- Load10X_Spatial(
    data.dir = spec$input_dir,
    filename = spec$count_h5,
    assay = "Spatial",
    slice = spec$slice,
    image = tissue_image,
    filter.matrix = TRUE
  )

  # Keep in-tissue spots ONLY. Load10X_Spatial's filter.matrix filters the image,
  # not the count matrix: the MG thymus h5 is already filtered (no-op here),
  # but the Engblom RAW h5 carries all ~4992 spots, so the object would otherwise
  # keep the ~2471 off-tissue background spots. The tissue image was read with
  # filter.matrix = TRUE, so its cells are exactly the in-tissue barcodes --
  # restrict the object to them. (Verified: tonsil 4992 -> 2521 in-tissue.)
  in_tissue_spots <- Cells(spatial_object[[spec$slice]])
  spatial_object <- spatial_object[, in_tissue_spots]

  spatial_object$sample_id <- spec$sample
  spatial_object$donor_id <- spec$donor_id
  spatial_object$tissue <- spec$tissue
  spatial_object$study <- spec$study
  spatial_object$visium_id <- spec$visium_id

  spatial_object <- NormalizeData(spatial_object, assay = "Spatial", verbose = FALSE)
  spatial_object <- ScaleData(spatial_object, assay = "Spatial", verbose = FALSE)
  spatial_object <- FindVariableFeatures(
    spatial_object,
    assay = "Spatial",
    nfeatures = number_variable_features,
    verbose = FALSE
  )
  spatial_object <- RunPCA(spatial_object, assay = "Spatial", npcs = number_pcs, verbose = FALSE)
  spatial_object <- FindNeighbors(spatial_object, reduction = "pca", dims = seq_len(number_pcs), verbose = FALSE)
  spatial_object <- FindClusters(spatial_object, resolution = cluster_resolution, verbose = FALSE)
  spatial_object <- RunUMAP(spatial_object, reduction = "pca", dims = seq_len(number_pcs), verbose = FALSE)
  spatial_object <- RunALRA(spatial_object)

  dir.create(dirname(spec$output_path), recursive = TRUE, showWarnings = FALSE)
  saveRDS(spatial_object, spec$output_path)
  message("  saved -> ", spec$output_path)

  rm(spatial_object, tissue_image)
  gc()
}

message("Original spatial Seurat processing complete.")
