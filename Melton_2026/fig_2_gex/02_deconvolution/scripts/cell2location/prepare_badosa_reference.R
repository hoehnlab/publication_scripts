# Export the Massoni-Badosa tonsil scRNA atlas (public) as the cell2location reference bundle.
# Input : raw_data/badosa_tonsil/scRNA-seq/20230911_tonsil_atlas_rna_seurat_obj.rds (public atlas)
# Output: 02_deconvolution/analysis/cell2location_analysis/inputs/badosa_tonsil_reference_*
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(rhdf5)
})

out_dir <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/02_deconvolution/analysis/cell2location_analysis/inputs")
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
    coords <- SeuratObject::GetTissueCoordinates(
      object[[image_name]],
      scale = "lowres"
    )
    if ("cell" %in% colnames(coords)) {
      as.character(coords$cell)
    } else {
      rownames(coords)
    }
  }), use.names = FALSE)
  unique(barcodes)
}

write_csc_h5 <- function(counts, metadata, prefix) {
  h5_file <- paste0(prefix, "_counts.h5")
  if (file.exists(h5_file)) file.remove(h5_file)
  h5createFile(h5_file)
  h5createDataset(h5_file, "x", dims = length(counts@x),
                  chunk = min(1000000, length(counts@x)),
                  storage.mode = "double", level = 4)
  h5createDataset(h5_file, "i", dims = length(counts@i),
                  chunk = min(1000000, length(counts@i)),
                  storage.mode = "integer", level = 4)
  h5createDataset(h5_file, "p", dims = length(counts@p),
                  chunk = min(1000000, length(counts@p)),
                  storage.mode = "integer", level = 4)
  h5write(counts@x, h5_file, "x")
  h5write(counts@i, h5_file, "i")
  h5write(counts@p, h5_file, "p")
  h5write(as.integer(dim(counts)), h5_file, "dim")
  writeLines(rownames(counts), paste0(prefix, "_genes.txt"))
  writeLines(colnames(counts), paste0(prefix, "_barcodes.txt"))
  write.table(metadata, paste0(prefix, "_metadata.tsv"), sep = "\t",
              quote = FALSE, row.names = FALSE)
}

# Badosa tonsil reference: retain the published annotations and add only the
# coarse label used for this deconvolution.
badosa_outputs <- file.path(out_dir, c(
  "badosa_tonsil_reference_counts.h5",
  "badosa_tonsil_reference_genes.txt",
  "badosa_tonsil_reference_barcodes.txt",
  "badosa_tonsil_reference_metadata.tsv",
  "badosa_reference_cell_counts.tsv"
))
if (!all(file.exists(badosa_outputs))) {
badosa_path <- file.path(Sys.getenv("ANALYSIS_ROOT"), "raw_data/badosa_tonsil/scRNA-seq/20230911_tonsil_atlas_rna_seurat_obj.rds")
badosa <- readRDS(badosa_path)
badosa_meta <- badosa[[]]
broad <- as.character(badosa_meta$annotation_level_1)
fine <- as.character(badosa_meta$annotation_20230508)

badosa_meta$celltype <- NA_character_
badosa_meta$celltype[broad == "GCBC"] <- "GC B"
badosa_meta$celltype[broad == "NBC_MBC" & grepl("MBC", fine, ignore.case = TRUE)] <- "Memory B"
badosa_meta$celltype[broad == "NBC_MBC" & is.na(badosa_meta$celltype)] <- "Naive/activated B"
badosa_meta$celltype[broad == "PC"] <- "Plasma/ASC"
badosa_meta$celltype[broad == "CD4_T" & grepl("Treg|Tfr", fine, ignore.case = TRUE)] <- "Treg/Tfr"
badosa_meta$celltype[broad == "CD4_T" & grepl("Tfh", fine, ignore.case = TRUE) & is.na(badosa_meta$celltype)] <- "Tfh"
badosa_meta$celltype[broad == "CD4_T" & is.na(badosa_meta$celltype)] <- "Conventional CD4"
badosa_meta$celltype[broad == "Cytotoxic" & grepl("NK|ILC", fine, ignore.case = TRUE)] <- "NK/ILC"
badosa_meta$celltype[broad == "Cytotoxic" & is.na(badosa_meta$celltype)] <- "CD8/cytotoxic T"
badosa_meta$celltype[broad %in% c("myeloid", "PDC")] <- "Myeloid/APC"
badosa_meta$celltype[broad == "FDC"] <- "FDC"
badosa_meta$celltype[broad == "epithelial"] <- "Other stromal/vascular"
badosa_meta$celltype[broad == "preBC"] <- "Naive/activated B"
badosa_meta$celltype[broad == "preTC"] <- "Developing T"

if (anyNA(badosa_meta$celltype)) {
  stop("Unmapped Badosa labels: ", paste(unique(broad[is.na(badosa_meta$celltype)]), collapse = ", "))
}

badosa_meta$reference_sample <- paste0("Badosa_", badosa_meta$donor_id)
badosa_meta$reference_dataset <- "Badosa_tonsil"
badosa_meta$cell <- rownames(badosa_meta)

badosa_meta <- badosa_meta[colnames(badosa), c(
  "cell", "reference_sample", "reference_dataset", "celltype",
  "donor_id", "annotation_level_1", "annotation_20230508"
), drop = FALSE]

badosa_counts <- raw_counts(badosa, assay = "RNA")
if (any(badosa_counts@x != round(badosa_counts@x))) stop("Badosa RNA counts are not integer-valued")
write_csc_h5(
  badosa_counts,
  badosa_meta,
  file.path(out_dir, "badosa_tonsil_reference")
)

write.table(
  as.data.frame(table(reference_dataset = badosa_meta$reference_dataset,
                      reference_sample = badosa_meta$reference_sample,
                      celltype = badosa_meta$celltype)),
  file.path(out_dir, "badosa_reference_cell_counts.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

rm(badosa, badosa_counts, badosa_meta)
gc()
} else {
  message("Reusing existing Badosa reference exports")
}
