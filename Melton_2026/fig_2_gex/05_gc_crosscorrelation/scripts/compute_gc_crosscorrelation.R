#!/usr/bin/env Rscript

# Figure 2 panel d: cross-correlation of pseudobulk gene expression between spot
# groups -- Tonsil GC, Thymus eGC, Tonsil non-GC, Thymus medulla (GC-excluded),
# Thymus cortex (GC- & medulla-excluded) -- to show GC expression is highly
# correlated between tonsil and thymus, and less so for the non-GC compartments.
#
# Data comes from the two multi-sample SIRUP objects (thymus.sirup.rds,
# tonsil.sirup.rds). For each section:
#   seu <- getSpatial(obj, s); lab <- fig2_region_labels(seu[[]])
# gives per-spot "gc"/"medulla"/"cortex"/NA with GC>medulla>cortex precedence
# already applied (so no setdiff here). GC spots = lab=="gc"; medulla = "medulla";
# cortex = "cortex"; tonsil non-GC = all non-GC spots. Each group is pooled per
# tissue, CP-million + log2 normalized over genes shared by all sections, then
# Pearson-correlated. Pseudobulk rowSums are accumulated per section (barcodes
# collide across tonsil sections) -- never rowSums across a merged matrix.
#
# Section set: all sections present in each object -- all 8 tonsil sections
# (6 Engblom + 2 Badosa) in Tonsil GC / Tonsil non-GC, and all 4 thymus sections
# (2 MG + 2 Yasumizu) in Thymus eGC. Medulla / cortex only exist on the 2
# MG slices, so Yasumizu / Badosa contribute nothing there automatically. We
# iterate the manifest and pull each section from its object.

suppressPackageStartupMessages({
  library(dplyr); library(data.table); library(Matrix); library(Seurat); library(SeuratObject)
})
fig2_paths <- Sys.getenv("FIG2_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R"))
if (!file.exists(fig2_paths)) fig2_paths <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R")
source(fig2_paths)
load_sirup()
out_dir <- fig2_analysis_dir("05_gc_crosscorrelation")

# Load the two multi-sample SIRUP objects once; pull sections from them below.
obj_by_group <- list(
  thymus = load_fig2_object("thymus"),
  tonsil = load_fig2_object("tonsil")
)

gc_label <- function(tissue) if (tissue == "Tonsil") "Tonsil GC" else "Thymus eGC"
groups <- c("Tonsil GC", "Thymus eGC", "Tonsil non-GC", "Thymus medulla", "Thymus cortex")

acc <- setNames(vector("list", length(groups)), groups)
hvg_list <- list(); n_spots <- list()
for (i in seq_len(nrow(gex_sample_manifest))) {
  spec <- gex_sample_manifest[i, ]
  message("=== ", spec$sample, " (", spec$tissue, ") ===")
  obj <- obj_by_group[[spec$object_group]]
  if (!spec$sample %in% spatialSamples(obj)) { warning("section not in object ", spec$sample); next }

  seu <- getSpatial(obj, spec$sample); DefaultAssay(seu) <- "Spatial"
  seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  hvg_list[[spec$sample]] <- VariableFeatures(seu)
  counts <- GetAssayData(seu, assay = "Spatial", layer = "counts")

  # Per-spot region labels (GC > medulla > cortex precedence ALREADY applied).
  meta <- seu[[]]
  lab <- fig2_region_labels(meta)
  names(lab) <- rownames(meta)
  gc_bc <- intersect(names(lab)[!is.na(lab) & lab == "gc"], colnames(counts))
  if (length(gc_bc) == 0L) { warning("no GC spots ", spec$sample); rm(seu, counts); gc(); next }
  rs <- function(bc) setNames(Matrix::rowSums(counts[, bc, drop = FALSE]), rownames(counts))

  acc[[gc_label(spec$tissue)]][[spec$sample]] <- rs(gc_bc)
  nr <- data.frame(sample = spec$sample, tissue = spec$tissue, n_gc = length(gc_bc), n_medulla = NA, n_cortex = NA, n_nongc = NA)
  if (spec$tissue == "Tonsil") {
    nong <- setdiff(colnames(counts), gc_bc)
    acc[["Tonsil non-GC"]][[spec$sample]] <- rs(nong); nr$n_nongc <- length(nong)
  } else {
    med    <- intersect(names(lab)[!is.na(lab) & lab == "medulla"], colnames(counts))
    cortex <- intersect(names(lab)[!is.na(lab) & lab == "cortex"],  colnames(counts))
    if (length(med))    acc[["Thymus medulla"]][[spec$sample]] <- rs(med)
    if (length(cortex)) acc[["Thymus cortex"]][[spec$sample]]  <- rs(cortex)
    nr$n_medulla <- length(med); nr$n_cortex <- length(cortex)
  }
  n_spots[[spec$sample]] <- nr
  message("  GC: ", length(gc_bc), if (spec$tissue == "Thymus") paste0(" | medulla: ", nr$n_medulla, " | cortex: ", nr$n_cortex) else "")
  rm(seu, counts); gc(verbose = FALSE)
}

all_vecs <- unlist(acc, recursive = FALSE)
common <- Reduce(intersect, lapply(all_vecs, names))
hvg_tab <- table(unlist(hvg_list))
min_sections <- ceiling(nrow(gex_sample_manifest) / 2)
hvg <- intersect(names(hvg_tab)[hvg_tab >= min_sections], common)
message("shared genes: ", length(common), " | HVGs: ", length(hvg))

prof <- sapply(groups, function(g) { m <- sapply(acc[[g]], function(v) v[common]); rowSums(m) })
cpm <- sweep(prof, 2, colSums(prof), "/") * 1e6
logm <- log2(cpm + 1)
cormat <- cor(logm[hvg, , drop = FALSE], method = "pearson")
fwrite(data.table(group = rownames(cormat), as.data.frame(cormat)), file.path(out_dir, "gc_crosscorrelation_matrix.csv"))

sec_cols <- list()
for (g in groups) for (s in names(acc[[g]])) {
  v <- acc[[g]][[s]][common]; v[is.na(v)] <- 0
  sec_cols[[paste(g, s, sep = "||")]] <- log2(v / sum(v) * 1e6 + 1)[hvg]
}
fwrite(data.table(gene = hvg, as.data.frame(do.call(cbind, sec_cols))), file.path(out_dir, "gc_crosscorrelation_section_profiles.csv"))
fwrite(rbindlist(n_spots), file.path(out_dir, "gc_crosscorrelation_spot_counts.csv"))
cat("\n=== Pearson correlation of log2(CPM+1) ===\n"); print(round(cormat, 4))
message("Wrote gc_crosscorrelation_matrix.csv to ", out_dir)
