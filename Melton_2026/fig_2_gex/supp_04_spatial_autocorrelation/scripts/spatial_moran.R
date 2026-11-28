#!/usr/bin/env Rscript

# Figure 2 GEX, step 08: spatial autocorrelation of
# germinal-center markers.
#
# For every Figure-2 section, compute global and local Moran's I (SIRUP) for the
# GC / T-zone markers AICDA, MS4A1, and CD3E, whole-tissue (all spots). Global
# Moran's I quantifies overall spatial structure per marker; local Moran's I
# (LISA) maps the hotspots. Moran's I is computed on the normalized Spatial
# counts (layer "data"), NOT the ALRA-imputed assay, because imputation smooths
# neighboring spots and would inflate autocorrelation.
#
# Load the two pooled SIRUP objects (thymus + tonsil) and call spatialMoran /
# spatialLocalMoran ONCE PER GENE on each whole object. Both build their own
# per-section neighbour graph, so results come back pre-split by section:
#   * spatialMoran returns `$summary` (one row per section, image =
#     "<sample>::<image>") and `$k`.
#   * spatialLocalMoran returns one bound per-spot table carrying `sample` and
#     `image` columns; split on `sample` to write per-section CSVs/maps.
# image_scale / swap_coords come from object metadata, so they are NOT passed.
#
# Outputs (in supp_04_spatial_autocorrelation/analysis):
#   spatial_moran_global.csv                         one row per sample x gene
#   <sample>/<sample>_<gene>_local_moran_z.{pdf,png} LISA hotspot maps
#   <sample>/<sample>_<gene>_local_moran.csv         per-spot local Moran's I

suppressPackageStartupMessages({
  library(dplyr)
  library(data.table)
  library(ggplot2)
  library(Seurat)
  library(SeuratObject)
})

fig2_paths <- Sys.getenv("FIG2_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R"))
if (!file.exists(fig2_paths)) {
  fig2_paths <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R")
}
source(fig2_paths)
load_sirup()

moran_genes <- c("AICDA", "MS4A1", "CD3E")
moran_assay <- "Spatial"
moran_layer <- "data"
out_dir <- fig2_analysis_dir("supp_04_spatial_autocorrelation")

save_pdf_png <- function(plot, stem, width = 7, height = 6) {
  for (ext in c("pdf", "png")) {
    ggsave(paste0(stem, ".", ext), plot = plot, width = width, height = height, dpi = 300)
  }
}

global_results <- list()

for (grp in c("thymus", "tonsil")) {
  message("\n--- Spatial autocorrelation for ", grp, " object ---")
  obj <- load_fig2_object(grp)
  # Set DefaultAssay to "Spatial" so the layer="data" fetch reads the normalized
  # Spatial assay (not ALRA).
  obj <- updateSpatial(obj, function(s) { SeuratObject::DefaultAssay(s) <- moran_assay; s })
  samples <- spatialSamples(obj)

  obj_genes <- unique(unlist(lapply(samples, function(s) rownames(getSpatial(obj, s)))))
  present_genes <- moran_genes[moran_genes %in% obj_genes]
  if (length(present_genes) < length(moran_genes)) {
    message("  Skipping absent gene(s): ", paste(setdiff(moran_genes, present_genes), collapse = ", "))
  }

  for (gene in present_genes) {
    # Global Moran's I -- one row per section in `$summary`.
    global <- spatialMoran(
      object = obj,
      variable = gene,
      variable_type = "feature",
      layer = moran_layer
    )
    for (j in seq_len(nrow(global$summary))) {
      srow <- global$summary[j, ]
      samp <- strsplit(as.character(srow$image), "::", fixed = TRUE)[[1L]][[1L]]
      mrow <- gex_sample_manifest[gex_sample_manifest$sample == samp, ]
      global_results[[paste(samp, gene, sep = "_")]] <- tibble::tibble(
        sample = samp,
        label = mrow$label[[1L]],
        tissue = mrow$tissue[[1L]],
        condition = mrow$condition[[1L]],
        gene = gene,
        moran_i = srow$moran_i,
        expectation = srow$expectation,
        variance = srow$variance,
        statistic = srow$statistic,
        p_value = srow$p_value,
        k = global$k
      )
    }

    # Local Moran's I (LISA) -- one bound per-spot table across all sections.
    local_moran <- spatialLocalMoran(
      object = obj,
      variable = gene,
      variable_type = "feature",
      layer = moran_layer
    )

    # Split on `sample` to write per-section CSVs + hotspot maps.
    for (samp in unique(local_moran$sample)) {
      sub <- local_moran[local_moran$sample == samp, , drop = FALSE]
      mrow <- gex_sample_manifest[gex_sample_manifest$sample == samp, ]
      sample_out_dir <- file.path(out_dir, samp)
      dir.create(sample_out_dir, recursive = TRUE, showWarnings = FALSE)
      fwrite(sub, file.path(sample_out_dir, paste0(samp, "_", gene, "_local_moran.csv")))

      lisa_plot <- plotSpatialLocalMoran(
        object = obj,
        local_moran = local_moran,
        value_col = "z_i",
        images = unique(sub$image),
        title = paste0(mrow$label[[1L]], " — ", gene, " local Moran's I (z)")
      )
      save_pdf_png(lisa_plot, file.path(sample_out_dir, paste0(samp, "_", gene, "_local_moran_z")))
    }
  }

  rm(obj)
  gc()
}

global_table <- bind_rows(global_results)
fwrite(global_table, file.path(out_dir, "spatial_moran_global.csv"))

message("\nWrote global Moran's I for ", nrow(global_table), " sample x gene combinations.")
message("Completed spatial autocorrelation step.")
