#!/usr/bin/env Rscript
# Mean cell-type composition per REGION, for Fig 2 panel c (stacked bar).
# Regions:
#   Tonsil GC, Tonsil non-GC          -- 6 Engblom tonsil sections
#   Thymus eGC, Thymus medulla, Thymus cortex -- 2 MG thymus slices
# Medulla/cortex come from the thymus polygons (stored in the thymus object);
# precedence GC > medulla > cortex, so a spot in a GC is never also counted as
# medulla/cortex, and medulla wins over cortex. Per-spot proportions (sum to 1)
# are averaged within each region. Output has the full 15 cell types; the figure
# collapses Myeloid/APC + stromal into "Other" at plot time.
#
# Proportions come from the object meta.data (the 15 celltype_order columns
# ingested from cell2location) and region membership comes from
# fig2_region_labels() on the stored polygons. Barcodes collide across tonsil
# sections, so everything runs per section via getSpatial; no merged matrix is
# pooled.
#
# Scope:
#   - Tonsil GC / non-GC: the 6 Engblom sections only
#     (tissue=="Tonsil" & study=="Engblom" & !is_additional).
#   - Thymus eGC / medulla / cortex: the 2 MG slices only
#     (thymus_slice1, thymus_slice2).
suppressPackageStartupMessages({
  library(dplyr); library(data.table); library(Seurat); library(SeuratObject)
})
fig2_paths <- Sys.getenv("FIG2_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R"))
if (!file.exists(fig2_paths)) fig2_paths <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R")
source(fig2_paths)
load_sirup()

out_dir <- fig2_analysis_dir("04_polygon_summaries")

# Accumulate sum-of-proportions and spot count per region, then mean = sum / n.
acc <- new.env()
add_region <- function(region, props, bcs) {
  bcs <- intersect(bcs, rownames(props))
  if (!length(bcs)) return(invisible())
  s <- colSums(props[bcs, celltype_order, drop = FALSE], na.rm = TRUE)
  if (is.null(acc[[region]])) acc[[region]] <- list(sum = s, n = length(bcs))
  else { acc[[region]]$sum <- acc[[region]]$sum + s; acc[[region]]$n <- acc[[region]]$n + length(bcs) }
}

# Per-section proportion matrix (barcodes x 15 celltypes), restricted to spots
# that actually carry proportions.
section_props <- function(obj, s) {
  meta <- getSpatial(obj, s)[[]]
  m <- as.matrix(meta[, celltype_order, drop = FALSE])
  m[rowSums(!is.na(m)) > 0, , drop = FALSE]
}

# ---- tonsil (6 Engblom sections): GC vs non-GC ----
ton_obj <- load_fig2_object("tonsil")
ton <- gex_sample_manifest %>% filter(tissue == "Tonsil", study == "Engblom", !is_additional)
for (s in ton$sample) {
  meta <- getSpatial(ton_obj, s)[[]]
  lab <- fig2_region_labels(meta); names(lab) <- rownames(meta)
  m <- section_props(ton_obj, s)
  gcb <- rownames(m)[!is.na(lab[rownames(m)]) & lab[rownames(m)] == "gc"]
  add_region("Tonsil GC", m, gcb)
  add_region("Tonsil non-GC", m, setdiff(rownames(m), gcb))
  message(s, ": GC=", length(gcb), " nonGC=", nrow(m) - length(gcb))
}
rm(ton_obj); base::gc(verbose = FALSE)

# ---- thymus (2 MG slices only): eGC / medulla / cortex ----
thy_obj <- load_fig2_object("thymus")
for (s in c("thymus_slice1", "thymus_slice2")) {
  meta <- getSpatial(thy_obj, s)[[]]
  lab <- fig2_region_labels(meta); names(lab) <- rownames(meta)
  m <- section_props(thy_obj, s)
  rn <- rownames(m); rl <- lab[rn]
  # fig2_region_labels already applies GC > medulla > cortex precedence.
  gcb    <- rn[!is.na(rl) & rl == "gc"]
  med    <- rn[!is.na(rl) & rl == "medulla"]
  cortex <- rn[!is.na(rl) & rl == "cortex"]
  add_region("Thymus eGC", m, gcb)
  add_region("Thymus medulla", m, med)
  add_region("Thymus cortex", m, cortex)
  message(s, ": eGC=", length(gcb), " medulla=", length(med), " cortex=", length(cortex))
}
rm(thy_obj); base::gc(verbose = FALSE)

region_levels <- c("Tonsil GC", "Tonsil non-GC", "Thymus eGC", "Thymus medulla", "Thymus cortex")
out <- rbindlist(lapply(intersect(region_levels, ls(acc)), function(r) {
  a <- acc[[r]]
  data.table(region = r, celltype = names(a$sum),
             mean_proportion = as.numeric(a$sum / a$n), n_spots = a$n)
}))
fwrite(out, file.path(out_dir, "region_celltype_proportions.csv"))
cat("\n=== region totals (should be ~1) + n_spots ===\n")
print(out[, .(total = round(sum(mean_proportion), 3), n_spots = unique(n_spots)), by = region])
cat("\nWrote region_celltype_proportions.csv to", out_dir, "\n")
