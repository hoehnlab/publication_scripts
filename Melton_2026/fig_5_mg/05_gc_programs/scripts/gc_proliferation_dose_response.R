#!/usr/bin/env Rscript
# Per-GC proliferation score (UCell: Hallmark E2F_TARGETS + G2M_CHECKPOINT) on the
# Visium GEX, joined to per-GC blood export. Feeds the Fig 5 panel-g
# dose-response (GC proliferation score vs # clones exported to blood).
# GC spot -> gc_id comes from the 04_gc_pseudobulk_deg gc_spot_metadata.
suppressPackageStartupMessages({ library(data.table); library(dplyr); library(Seurat); library(UCell); library(msigdbr) })
ms <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_5_mg/00_shared/scripts")
source(file.path(ms, "paths_ms.R"))
out_dir <- fig5ms_analysis_dir("05_gc_programs")
set.seed(20260930)

spot_meta <- fread(file.path(fig5ms_dir, "04_gc_pseudobulk_deg", "analysis", "gc_spot_metadata.csv"))
slide_by_sample <- c(thymus_slice1 = "mg_thymus_slice1", thymus_slice2 = "mg_thymus_slice2")
manifest <- ms_gex_manifest   # thymus_slice1/2 GEX objects (from paths_ms)

msig <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = "H"),
                 error = function(e) msigdbr::msigdbr(species = "Homo sapiens", category = "H"))
prolif <- unique(msig$gene_symbol[msig$gs_name %in% c("HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT")])

spot_scores <- list()
for (i in seq_len(nrow(manifest))) {
  row <- manifest[i, ]; slide <- unname(slide_by_sample[row$sample])
  bc <- spot_meta$barcode[spot_meta$slide == slide]
  obj <- readRDS(row$object_path)
  obj <- subset(obj, cells = intersect(colnames(obj), bc))
  obj <- NormalizeData(obj, assay = "Spatial", verbose = FALSE)
  sc <- UCell::ScoreSignatures_UCell(SeuratObject::GetAssayData(obj, assay = "Spatial", layer = "data"),
                                     features = list(Proliferation = prolif), name = "")
  spot_scores[[slide]] <- data.frame(slide = slide, barcode = rownames(sc), Proliferation = as.numeric(sc[, 1]))
  rm(obj); gc()
}
spot_scores <- bind_rows(spot_scores)

gc_prolif <- spot_meta %>% inner_join(spot_scores, by = c("slide", "barcode")) %>%
  group_by(gc_id) %>% summarise(Proliferation = mean(Proliferation), .groups = "drop")

# Export counts per GC: map "Thymus slice S GCn" -> mg_thymus_sliceS_gc_n.
exp <- fread(file.path(fig5ms_dir, "03_gc_exporters", "analysis", "gc_export_summary.csv"))
exp[, slice := as.integer(sub(".*slice ([0-9]+).*", "\\1", gc))]
exp[, poly  := as.integer(sub(".*GC([0-9]+)$", "\\1", gc))]
exp[, gc_id := sprintf("mg_thymus_slice%d_gc_%d", slice, poly)]

dose <- gc_prolif %>% inner_join(exp[, .(gc_id, slice, n_clones, n_blood_connected)], by = "gc_id") %>%
  mutate(slice = factor(paste("Slice", slice)))
fwrite(dose, file.path(out_dir, "dose_response_table.csv"))
ct <- suppressWarnings(cor.test(dose$Proliferation, dose$n_blood_connected, method = "spearman"))
cat(sprintf("Spearman proliferation vs n_blood_connected: rho=%.3f p=%.4f (n=%d GCs)\n",
            unname(ct$estimate), ct$p.value, nrow(dose)))
cat("DONE_12\n")
