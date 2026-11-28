#!/usr/bin/env Rscript

# Figure 2 GEX: per-polygon summaries for the pooled-by-tissue panels.
#
# For every GC polygon in all 12 sections, compute three things and write tidy
# CSVs (one row per polygon x {celltype|gene}):
#   - cell-type proportions   -> polygon_celltype_proportions.csv   (panel e)
#   - mean marker expression  -> polygon_marker_expression.csv      (panel f)
#   - global Moran's I         -> polygon_moran.csv                  (panel g)
#
# Load the two pooled SIRUP objects (thymus + tonsil) and, per section
# (getSpatial), read:
#   - cell-type proportions straight from the section's meta.data (the 15
#     celltype_order columns ingested from cell2location).
#   - GC membership from fig2_region_labels() (GC > medulla > cortex), and the
#     per-spot GC number from the stored primary polygon_id "<sample>::gc_<N>".
# Barcodes collide across tonsil sections, so everything runs per section via
# getSpatial and carries `sample`; no merged matrix is ever pooled.
#
# Assay choices:
#   - mean expression + Moran's I use the normalized Spatial "data" layer, NOT the
#     ALRA-imputed assay -- imputation smooths neighbors and would distort
#     per-polygon means and inflate spatial autocorrelation.
# Moran needs a neighbourhood, so polygons with fewer than MIN_MORAN_SPOTS spots
# are skipped and logged rather than given a meaningless value.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(data.table)
  library(Seurat)
  library(SeuratObject)
})

fig2_paths <- Sys.getenv("FIG2_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R"))
if (!file.exists(fig2_paths)) {
  fig2_paths <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R")
}
source(fig2_paths)
load_sirup()

MIN_MORAN_SPOTS <- 8L        # need > k (=6) neighbours for a stable Moran's I
out_dir <- fig2_analysis_dir("04_polygon_summaries")

proportions_rows <- list()
expression_rows <- list()
moran_rows <- list()

# Scope: every GC polygon in all 12 sections.
for (grp in c("thymus", "tonsil")) {
  obj <- load_fig2_object(grp)

  for (s in spatialSamples(obj)) {
    spec <- gex_sample_manifest[gex_sample_manifest$sample == s, ]
    message("\n=== ", s, " (", spec$label, ") ===")

    seu <- getSpatial(obj, s)
    SeuratObject::DefaultAssay(seu) <- "Spatial"
    meta <- seu[[]]

    # --- GC polygon membership (barcode -> polygon number) ---
    # fig2_region_labels applies GC > medulla > cortex; take the GC spots, then
    # recover the per-spot GC number from the primary polygon_id "<sample>::gc_<N>".
    lab <- fig2_region_labels(meta)
    gc_cells <- colnames(seu)[!is.na(lab) & lab == "gc"]
    if (length(gc_cells) == 0L) {
      warning("No GC spots for ", s, "; skipping.", call. = FALSE)
      rm(seu); gc(); next
    }
    poly_by_bc <- sub("^.*::gc_", "", as.character(meta[gc_cells, "polygon_id"]))
    if (any(grepl("::", poly_by_bc))) {
      stop("A GC spot's primary polygon_id is not a GC polygon in ", s)
    }
    names(poly_by_bc) <- gc_cells
    region <- data.frame(barcode = gc_cells, polygon = unname(poly_by_bc),
                         stringsAsFactors = FALSE)
    polys <- sort(unique(region$polygon))

    # --- (e) cell-type proportions within each polygon (FROM THE OBJECT) ---
    # Proportions are the 15 celltype_order columns ingested from cell2location.
    # Restrict to spots that actually carry proportions, so n_spots counts only
    # barcodes present in the cell2location output.
    has_prop <- rowSums(!is.na(meta[gc_cells, celltype_order, drop = FALSE])) > 0
    prop_cells <- gc_cells[has_prop]
    if (length(prop_cells) > 0L) {
      props_wide <- as.data.frame(meta[prop_cells, celltype_order, drop = FALSE],
                                  check.names = FALSE)
      props_wide$barcode <- rownames(props_wide)
      props_wide$polygon <- poly_by_bc[props_wide$barcode]
      props_poly <- props_wide %>%
        tidyr::pivot_longer(cols = dplyr::all_of(celltype_order),
                            names_to = "celltype", values_to = "proportion") %>%
        group_by(polygon, celltype) %>%
        summarize(mean_proportion = mean(proportion, na.rm = TRUE),
                  n_spots = n_distinct(barcode), .groups = "drop") %>%
        mutate(sample = s, tissue = spec$tissue, label = spec$label)
      proportions_rows[[s]] <- props_poly
    } else {
      warning("No GC spots carry cell2location proportions for ", s, call. = FALSE)
    }

    # --- (f) mean marker expression within each polygon (normalized Spatial data) ---
    present_genes <- intersect(key_marker_genes, rownames(seu))
    if (length(present_genes) > 0L) {
      expr <- SeuratObject::GetAssayData(seu, assay = "Spatial", layer = "data")[present_genes, , drop = FALSE]
      for (pg in polys) {
        bc <- intersect(region$barcode[region$polygon == pg], colnames(expr))
        if (length(bc) == 0L) next
        m <- Matrix::rowMeans(expr[, bc, drop = FALSE])
        expression_rows[[paste(s, pg, sep = "_")]] <- data.frame(
          sample = s, tissue = spec$tissue, label = spec$label,
          polygon = pg, gene = names(m), mean_expression = as.numeric(m),
          n_spots = length(bc), row.names = NULL
        )
      }
    }

    # The type-I IFN score uses the full MSigDB hallmark IFN-alpha set via UCell in
    # subfigures/supp/supp_2_ifn_score.

    # --- (g) per-polygon global Moran's I (normalized Spatial data) ---
    # Build a light IMAGE-FREE Seurat (marker genes + x/y coords in metadata).
    # Subsetting a VisiumV2 object by cells errors on the image slot, so we avoid
    # the image entirely; spatialMoran then reads coords from metadata. Coordinates
    # are taken at the section's image_scale + swap (from the manifest).
    moran_genes <- intersect(key_marker_genes, rownames(seu))
    image_name <- SeuratObject::Images(seu)[[1]]
    coords <- as.data.frame(SeuratObject::GetTissueCoordinates(seu, image = image_name, scale = spec$image_scale))
    coords$barcode <- rownames(coords)
    xc <- intersect(c("x", "imagecol", "col"), colnames(coords))[[1]]
    yc <- intersect(c("y", "imagerow", "row"), colnames(coords))[[1]]
    coords <- coords[, c("barcode", xc, yc)]
    colnames(coords) <- c("barcode", "x", "y")
    if (isTRUE(spec$swap_coords)) coords <- coords %>% mutate(.t = x, x = y, y = .t) %>% select(-.t)

    data_mat <- SeuratObject::GetAssayData(seu, assay = "Spatial", layer = "data")[moran_genes, , drop = FALSE]
    common <- intersect(colnames(data_mat), coords$barcode)
    data_mat <- data_mat[, common, drop = FALSE]
    obj_if <- SeuratObject::CreateSeuratObject(counts = data_mat)
    obj_if <- SeuratObject::SetAssayData(obj_if, layer = "data", new.data = data_mat)
    cm <- coords[match(common, coords$barcode), ]
    obj_if$x <- cm$x
    obj_if$y <- cm$y

    for (pg in polys) {
      bc <- intersect(region$barcode[region$polygon == pg], colnames(obj_if))
      if (length(bc) < MIN_MORAN_SPOTS) {
        message("  polygon ", pg, ": ", length(bc), " spots (< ", MIN_MORAN_SPOTS, "), skipping Moran")
        next
      }
      sub <- obj_if[, bc]
      for (gene in moran_genes) {
        res <- tryCatch(
          spatialMoran(object = sub, variable = gene, variable_type = "feature",
                       layer = "data", image_scale = "lowres", swap_coords = FALSE),
          error = function(e) { message("  Moran failed for polygon ", pg, " ", gene, ": ", conditionMessage(e)); NULL }
        )
        if (is.null(res)) next
        moran_rows[[paste(s, pg, gene, sep = "_")]] <- data.frame(
          sample = s, tissue = spec$tissue, label = spec$label,
          polygon = pg, gene = gene,
          moran_i = unname(res$test$estimate[["Moran I statistic"]]),
          p_value = res$test$p.value, n_spots = length(bc), k = res$k, row.names = NULL
        )
      }
    }
    rm(obj_if, seu); gc()
  }
  rm(obj); gc()
}

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
fwrite(bind_rows(proportions_rows), file.path(out_dir, "polygon_celltype_proportions.csv"))
fwrite(bind_rows(expression_rows), file.path(out_dir, "polygon_marker_expression.csv"))
fwrite(bind_rows(moran_rows), file.path(out_dir, "polygon_moran.csv"))

message("\nWrote per-polygon summaries to: ", out_dir)
message("  proportions rows: ", nrow(bind_rows(proportions_rows)))
message("  expression rows:  ", nrow(bind_rows(expression_rows)))
message("  moran rows:       ", nrow(bind_rows(moran_rows)))
