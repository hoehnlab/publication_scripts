# Helpers for the fig_5_mg analysis steps on the single multi-sample SIRUP
# object. Source AFTER paths_ms.R and devtools::load_all(sirup_path).

# The combined receptor (AIRR) table, as a data.frame.
ms_receptors <- function(obj) as.data.frame(getReceptors(obj, slot = "BCR"))

# Per-spatial-sequence GC membership from the combined gc_clonal_dominance.
# Matching is on (sample, barcode) because 10x barcodes repeat across slices.
# Returns a data.frame: tissue_seq_id, sample, barcode_10x, polygon (bare int), in_gc=TRUE.
ms_gc_sequences <- function(obj) {
  reg <- as.data.frame(getAnalysis(obj, "gc_clonal_dominance")$region_spatial_ids)
  reg_key <- paste(reg$sample, reg$spatial_id)
  reg_poly <- stats::setNames(as.integer(sub(".*::", "", reg$polygon)), reg_key)
  r <- as.data.frame(getReceptors(obj, slot = "BCR"))
  r <- r[!is.na(r$barcode_10x), , drop = FALSE]
  key <- paste(r$sample, r$barcode_10x)
  keep <- key %in% names(reg_poly)
  data.frame(tissue_seq_id = as.character(r$tissue_seq_id[keep]),
             sample = as.character(r$sample[keep]),
             barcode_10x = as.character(r$barcode_10x[keep]),
             polygon = unname(reg_poly[key[keep]]),
             in_gc = TRUE, stringsAsFactors = FALSE)
}

# tissue_seq_id values of spatial sequences located in any GC polygon.
ms_gc_seq_ids <- function(obj) unique(ms_gc_sequences(obj)$tissue_seq_id)
