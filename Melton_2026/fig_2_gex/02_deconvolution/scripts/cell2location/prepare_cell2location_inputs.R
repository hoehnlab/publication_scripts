suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

# Export raw Spatial counts + tissue-spot barcodes PER SECTION from the two SIRUP
# objects, as the per-sample inputs to the cell2location spatial fit.
fig2_paths <- Sys.getenv("FIG2_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R"))
if (!file.exists(fig2_paths)) fig2_paths <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R")
source(fig2_paths)
load_sirup()

c2l_dir <- file.path(fig2_analysis_dir("02_deconvolution"), "cell2location_analysis")
out_dir <- file.path(c2l_dir, "inputs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

raw_counts <- function(object, assay) {
  if (inherits(object[[assay]], "Assay5")) {
    object <- JoinLayers(object, assay = assay)
    return(LayerData(object, assay = assay, layer = "counts"))
  }
  GetAssayData(object, assay = assay, layer = "counts")
}

write_sparse_bundle <- function(counts, metadata, prefix) {
  writeMM(counts, paste0(prefix, "_counts.mtx"))
  writeLines(rownames(counts), paste0(prefix, "_genes.txt"))
  writeLines(colnames(counts), paste0(prefix, "_barcodes.txt"))
  write.table(metadata, paste0(prefix, "_metadata.tsv"), sep = "\t",
              quote = FALSE, row.names = FALSE)
}

tissue_barcodes <- function(object) {
  image_names <- Images(object)
  if (length(image_names) == 0L) {
    stop("Spatial object has no Seurat image from which to identify tissue locations")
  }
  barcodes <- unlist(lapply(image_names, function(image_name) {
    coords <- SeuratObject::GetTissueCoordinates(object[[image_name]], scale = "lowres")
    if ("cell" %in% colnames(coords)) as.character(coords$cell) else rownames(coords)
  }), use.names = FALSE)
  unique(barcodes)
}

# Section -> object-group map, from the manifest.
section_group <- setNames(gex_sample_manifest$object_group, gex_sample_manifest$sample)
objects <- list(thymus = load_fig2_object("thymus"), tonsil = load_fig2_object("tonsil"))

samples <- names(section_group)
.cli <- commandArgs(trailingOnly = TRUE)
if ("--sample" %in% .cli) {
  sel <- .cli[which(.cli == "--sample") + 1L]
  if (!all(sel %in% samples)) stop("Unknown --sample: ", paste(setdiff(sel, samples), collapse = ", "))
  samples <- sel
  message("Restricting cell2location input export to: ", paste(sel, collapse = ", "))
}

spatial_filter_summary <- vector("list", length(samples)); names(spatial_filter_summary) <- samples
for (sample_name in samples) {
  prefix <- file.path(out_dir, sample_name)
  spatial <- getSpatial(objects[[section_group[[sample_name]]]], sample_name)
  counts <- raw_counts(spatial, assay = "Spatial")
  if (any(counts@x != round(counts@x))) stop(sample_name, " Spatial counts are not integer-valued")
  coordinate_barcodes <- tissue_barcodes(spatial)
  missing_from_counts <- setdiff(coordinate_barcodes, colnames(counts))
  if (length(missing_from_counts) > 0L) {
    stop(sample_name, " has ", length(missing_from_counts), " tissue-coordinate barcodes absent from counts")
  }
  keep_barcodes <- colnames(counts)[colnames(counts) %in% coordinate_barcodes]
  if (length(keep_barcodes) == 0L) stop(sample_name, " has no count barcodes with tissue coordinates")
  spatial_filter_summary[[sample_name]] <- data.frame(
    sample = sample_name, n_count_barcodes = ncol(counts),
    n_coordinate_barcodes = length(coordinate_barcodes),
    n_exported_barcodes = length(keep_barcodes),
    n_dropped_without_coordinates = ncol(counts) - length(keep_barcodes),
    stringsAsFactors = FALSE
  )
  counts <- counts[, keep_barcodes, drop = FALSE]
  spot_meta <- data.frame(barcode = colnames(counts), sample = sample_name, stringsAsFactors = FALSE)
  write_sparse_bundle(counts, spot_meta, prefix)
  message("exported ", sample_name, ": ", length(keep_barcodes), " spots")
  rm(spatial, counts); gc(verbose = FALSE)
}

write.table(do.call(rbind, spatial_filter_summary),
  file.path(out_dir, "spatial_tissue_barcode_filter_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE)
message("Finished preparing Cell2location inputs in ", out_dir)
