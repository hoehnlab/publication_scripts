#!/usr/bin/env Rscript

# Figure 2 GEX, step 01.
#
# Process the 4 additional adult Visium sections for GC-level expression
# analysis: Yasumizu MG thymic hyperplasia (HP_1_1, HP_2_1) and Badosa adult
# tonsil (BCLL-2-T, BCLL-14-T). Each section is loaded with its high-resolution
# tissue image, processed independently, imputed with ALRA for visualization,
# and saved as a separate Seurat object. Raw Spatial counts stay unchanged.
#
# The saved .rds paths match the object_path of the 4 is_additional rows in the
# shared sample manifest, so later steps read exactly these files.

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
# Processing settings (shared across all sections)
# -----------------------------------------------------------------------------

number_variable_features <- 2000L
number_pcs <- 30L
cluster_resolution <- 0.8
set.seed(20260717)

# -----------------------------------------------------------------------------
# Per-section config. Input dirs, tissue image, and per-section metadata are not
# in the manifest, so they live here; the OUTPUT .rds path is pulled from the
# manifest so it always matches the is_additional rows other steps read.
# -----------------------------------------------------------------------------

process_config <- tibble::tribble(
  ~sample,            ~slice,      ~donor_id,   ~tissue,              ~study,      ~input_rel,
  "yasumizu_hp_1_1",  "HP_1_1",    "HP_1",      "ectopic_thymic_gc",  "Yasumizu",  "yasumizu_thymus/processed/HP_1_1",
  "yasumizu_hp_2_1",  "HP_2_1",    "HP_2",      "ectopic_thymic_gc",  "Yasumizu",  "yasumizu_thymus/processed/HP_2_1",
  "badosa_bcll_2_t",  "BCLL-2-T",  "BCLL-2-T",  "tonsil_gc",          "Badosa",    "badosa_tonsil/spatial_transcriptomics/BCLL-2-T",
  "badosa_bcll_14_t", "BCLL-14-T", "BCLL-14-T", "tonsil_gc",          "Badosa",    "badosa_tonsil/spatial_transcriptomics/BCLL-14-T"
)
process_config$input_dir <- file.path(project_dir, process_config$input_rel)
process_config$output_path <- gex_sample_manifest$object_path[
  match(process_config$sample, gex_sample_manifest$sample)
]

for (i in seq_len(nrow(process_config))) {
  spec <- process_config[i, ]
  message("Processing ", spec$study, " ", spec$slice)

  tissue_image <- Read10X_Image(
    image.dir = spec$input_dir,
    image.name = "tissue_hires_image.png",
    filter.matrix = TRUE
  )
  spatial_object <- Load10X_Spatial(
    data.dir = spec$input_dir,
    filename = "filtered_feature_bc_matrix.h5",
    assay = "Spatial",
    slice = spec$slice,
    image = tissue_image,
    filter.matrix = TRUE
  )
  spatial_object$sample_id <- spec$slice
  spatial_object$donor_id <- spec$donor_id
  spatial_object$tissue <- spec$tissue
  spatial_object$study <- spec$study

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

  rm(spatial_object, tissue_image)
  gc()
}

message("Additional spatial Seurat processing complete.")
