#!/usr/bin/env Rscript
# Ingest the cell2location per-spot proportions INTO the two SIRUP objects, so
# every downstream step (composition, IFN, panels b/c) reads deconvolution from
# the object rather than loose CSVs.
#
# For each section, each spot gets:
#   - 15 proportion columns, named exactly by cell type (celltype_order), and
#   - `cell_type`: the argmax cell type (factor, celltype_order levels).
# Spots absent from the cell2location output (none expected -- the fit covers the
# exported tissue spots) get NA. Objects are saved back in place.
suppressPackageStartupMessages({ library(data.table); library(Seurat); library(SeuratObject) })
fig2_paths <- Sys.getenv("FIG2_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R"))
if (!file.exists(fig2_paths)) fig2_paths <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R")
source(fig2_paths)
load_sirup()

results_dir <- file.path(fig2_analysis_dir("02_deconvolution"), "cell2location_analysis", "results")

read_props <- function(sample) {
  f <- file.path(results_dir, sample, "cell2location_proportions.csv")
  if (!file.exists(f)) stop("Missing cell2location proportions: ", f)
  d <- as.data.frame(fread(f))
  rn <- d[[1]]                              # first column = barcode
  m <- as.matrix(d[, -1, drop = FALSE]); rownames(m) <- rn
  m
}

add_props_to_section <- function(seu, m) {
  cts <- colnames(m)
  if (!all(cts %in% celltype_order)) {
    stop("Unexpected cell2location columns: ", paste(setdiff(cts, celltype_order), collapse = ", "))
  }
  bc <- colnames(seu)
  aligned <- matrix(NA_real_, nrow = length(bc), ncol = length(cts), dimnames = list(bc, cts))
  hit <- intersect(bc, rownames(m))
  aligned[hit, ] <- m[hit, cts]
  md <- as.data.frame(aligned, check.names = FALSE)
  # argmax cell type per spot (NA where no proportions)
  ct <- rep(NA_character_, length(bc))
  ok <- rowSums(!is.na(aligned)) > 0
  ct[ok] <- cts[max.col(replace(aligned[ok, , drop = FALSE], is.na(aligned[ok, , drop = FALSE]), -Inf), ties.method = "first")]
  md$cell_type <- factor(ct, levels = celltype_order)
  seu <- AddMetaData(seu, metadata = md)
  seu
}

for (group in c("thymus", "tonsil")) {
  message("== ingesting ", group, " ==")
  obj <- load_fig2_object(group)
  for (s in spatialSamples(obj)) {
    m <- read_props(s)
    obj <- updateSpatial(obj, function(seu) add_props_to_section(seu, m), sample_id = s)
    n_assigned <- sum(!is.na(getSpatial(obj, s)$cell_type))
    message("  ", s, ": proportions on ", n_assigned, "/", ncol(getSpatial(obj, s)), " spots")
  }
  saveSIRUP(obj, fig2_object_path(group))
  message("  saved ", group, " object with cell2location proportions + cell_type")
}
message("DONE ingesting cell2location proportions into both objects.")
