#!/usr/bin/env Rscript

# Do blood-connected thymic GCs differ transcriptionally from GCs that do not
# export clones to blood? Each MG thymus GC polygon is pseudobulked (raw Spatial
# counts summed over its spots) into one sample, labelled:
#   blood_connected : >=1 spatial clone touching the GC is also found in blood
#   thymus_only     : otherwise
# Differential expression uses limma-voom with SLICE as a covariate (the exporter
# GCs skew toward slice 2, so slice is adjusted for directly), then Reactome fgsea.
#
# GC blood-connectivity: spatial spot -> clone (via tissue_seq_id) -> reaches blood.

suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(Matrix); library(Seurat)
  library(edgeR); library(limma); library(statmod)
  library(fgsea); library(AnnotationDbi); library(org.Hs.eg.db)
})

# The GEX manifest gives object/polygon paths, image_scale, swap_coords;
# paths_ms gives the pooled clones, blood ids, and output dir.
msdir <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_5_mg/00_shared/scripts")
source(file.path(msdir, "paths_ms.R")); devtools::load_all(sirup_path, quiet = TRUE); source(file.path(msdir, "ms_helpers.R"))
manifest <- ms_gex_manifest   # thymus_slice1/2 GEX objects + GC polygons (from paths_ms)
ms_obj <- readSIRUP(mg_multisample_rds)

out_dir <- fig5ms_analysis_dir("04_gc_pseudobulk_deg")
plot_dir <- file.path(out_dir, "plots"); dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(20260828)
expression_assay <- "Spatial"; counts_layer <- "counts"
slide_by_sample <- c(thymus_slice1 = "mg_thymus_slice1", thymus_slice2 = "mg_thymus_slice2")

# Blood-connected clone ids (from the multisample object's combined AIRR).
pooled <- ms_receptors(ms_obj) %>%
  mutate(clone_id = as.character(clone_id), tissue_sample = as.character(tissue_sample),
         tissue_seq_id = as.character(tissue_seq_id)) %>%
  filter(!is.na(clone_id), nzchar(clone_id))
blood_clone_ids <- unique(pooled$clone_id[pooled$tissue_sample %in% c(blood_month0_samples, blood_month12_samples)])

# ---- Per-slice: subset to GC polygons, mark blood-connected spots, pseudobulk ----
gc_objects <- list(); gc_spot_meta <- list()
for (i in seq_len(nrow(manifest))) {
  row <- manifest[i, ]
  slide <- unname(slide_by_sample[row$sample])
  message("Subsetting ", row$label, " (", slide, ") to GC polygons")

  # spatial spot -> blood-connected? via this slice's receptors in the object.
  spot_blood <- as.data.frame(getReceptors(ms_obj, sample_id = slide, slot = "BCR")) %>%
    filter(!is.na(barcode_10x)) %>%
    mutate(reaches_blood = as.character(clone_id) %in% blood_clone_ids) %>%
    group_by(barcode = as.character(barcode_10x)) %>%
    summarise(spot_blood_connected = any(reaches_blood), .groups = "drop")

  spatial_object <- readRDS(row$object_path)
  polygons <- as.data.frame(fread(row$polygon_path))
  gc_object <- seuratSubsetPolygon(object = spatial_object, polygon = polygons,
                                   image_scale = row$image_scale, swap_coords = row$swap_coords,
                                   metadata = "polygon")
  gc_object$slide <- slide
  gc_object$gc_id <- paste0(slide, "_gc_", gc_object$polygon)

  md <- gc_object@meta.data %>%
    mutate(barcode = rownames(gc_object@meta.data)) %>%
    dplyr::select(barcode, slide, polygon, gc_id) %>%
    left_join(spot_blood, by = "barcode") %>%
    mutate(spot_blood_connected = tidyr::replace_na(spot_blood_connected, FALSE))
  gc_spot_meta[[slide]] <- md
  gc_objects[[slide]] <- gc_object
  rm(spatial_object, polygons); gc()
}

gc_spot_metadata <- bind_rows(gc_spot_meta)
fwrite(gc_spot_metadata, file.path(out_dir, "gc_spot_metadata.csv"))

# GC-level: group + spot counts. A GC is blood_connected if any spot is.
gc_meta <- gc_spot_metadata %>%
  group_by(slide, polygon, gc_id) %>%
  summarise(n_spots = n(), n_blood_spots = sum(spot_blood_connected),
            group = if_else(any(spot_blood_connected), "blood_connected", "thymus_only"),
            .groups = "drop") %>%
  mutate(pseudobulk_id = gsub("_", "-", gc_id))
fwrite(gc_meta, file.path(out_dir, "gc_group_assignments.csv"))
message("GCs: ", sum(gc_meta$group == "blood_connected"), " blood_connected, ",
        sum(gc_meta$group == "thymus_only"), " thymus_only")

# ---- Pseudobulk raw counts per GC ----
common_genes <- Reduce(intersect, lapply(gc_objects, function(o)
  rownames(SeuratObject::LayerData(o, assay = expression_assay, layer = counts_layer))))
gc_counts <- do.call(cbind, lapply(gc_objects, function(o) {
  m <- Seurat::AggregateExpression(o, assays = expression_assay, features = common_genes,
                                   group.by = "gc_id", return.seurat = FALSE, verbose = FALSE)[[expression_assay]]
  m[common_genes, , drop = FALSE]
}))
gc_meta <- gc_meta[match(colnames(gc_counts), gc_meta$pseudobulk_id), ]
stopifnot(!anyNA(gc_meta$pseudobulk_id))
fwrite(data.frame(gene = rownames(gc_counts), as.data.frame(gc_counts), check.names = FALSE),
       file.path(out_dir, "gc_pseudobulk_counts.csv"))

# ---- limma-voom, slice-adjusted ----
dge <- edgeR::DGEList(counts = round(as.matrix(gc_counts)))
dge <- edgeR::calcNormFactors(dge, method = "TMM")
gc_cpm <- edgeR::cpm(dge, normalized.lib.sizes = TRUE)
keep <- rowSums(as.matrix(gc_counts)) >= 10L & rowSums(gc_cpm >= 1) >= 2L
dge <- dge[keep, , keep.lib.sizes = FALSE]; dge <- edgeR::calcNormFactors(dge, method = "TMM")

gc_meta$group <- relevel(factor(gc_meta$group), ref = "thymus_only")
gc_meta$slide <- factor(gc_meta$slide)
mm <- model.matrix(~ slide + group, data = gc_meta)   # slice covariate + group
v <- limma::voom(dge, design = mm)
fit <- limma::eBayes(limma::lmFit(v, mm), robust = TRUE)
coef_name <- grep("^groupblood_connected$", colnames(mm), value = TRUE)
res <- limma::topTable(fit, coef = coef_name, number = Inf, sort.by = "P") %>%
  as.data.frame() %>% mutate(gene = rownames(.)) %>%
  transmute(gene, log2FC = logFC, mean_log_expr = AveExpr, stat = t,
            pvalue = P.Value, padj = adj.P.Val,
            direction = case_when(padj < 0.05 & logFC >= 1 ~ "Up in blood-connected",
                                  padj < 0.05 & logFC <= -1 ~ "Up in thymus-only", TRUE ~ "n.s."))
fwrite(res, file.path(out_dir, "deg_blood_connected_vs_thymus_only.csv"))
fwrite(res %>% filter(padj < 0.05, abs(log2FC) >= 1), file.path(out_dir, "deg_significant.csv"))
message("Significant DEGs (padj<0.05, |log2FC|>=1): ", sum(res$padj < 0.05 & abs(res$log2FC) >= 1, na.rm = TRUE))

# ---- Reactome fgsea on the moderated t-statistic ----
stat <- res$stat; names(stat) <- res$gene; stat <- sort(stat[is.finite(stat)], decreasing = TRUE)
entrez <- AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, names(stat), "ENTREZID", "SYMBOL", multiVals = "first")
rk <- data.frame(entrez = unname(entrez), stat = unname(stat)) %>% filter(!is.na(entrez)) %>%
  distinct(entrez, .keep_all = TRUE)
rstat <- sort(setNames(rk$stat, rk$entrez), decreasing = TRUE)
paths <- fgsea::reactomePathways(names(rstat))
# minSize lowered 15 -> 12 so the small IL-6 family set (14 genes in the ranked
# list here) is tested; the smaller eGC pseudobulks express fewer pathway genes.
fg <- fgsea::fgseaMultilevel(paths, rstat, minSize = 12, maxSize = 500) %>%
  as.data.frame() %>% arrange(padj, desc(abs(NES)))
fg$leadingEdge <- vapply(fg$leadingEdge, paste, character(1), collapse = ",")
fwrite(fg, file.path(out_dir, "reactome_fgsea.csv"))

# ---- Volcano ----
lab <- bind_rows(res %>% filter(direction != "n.s.", log2FC > 0) %>% slice_min(padj, n = 12),
                 res %>% filter(direction != "n.s.", log2FC < 0) %>% slice_min(padj, n = 12))
volcano <- ggplot2::ggplot(res, ggplot2::aes(log2FC, -log10(pmax(padj, .Machine$double.xmin)), color = direction)) +
  ggplot2::geom_hline(yintercept = -log10(0.05), linetype = 2, color = "grey50") +
  ggplot2::geom_vline(xintercept = c(-1, 1), linetype = 2, color = "grey50") +
  ggplot2::geom_point(alpha = 0.6, size = 1.1) +
  ggplot2::geom_text(data = lab, ggplot2::aes(label = gene), color = "black", size = 2.6, vjust = -0.5, check_overlap = TRUE) +
  ggplot2::scale_color_manual(values = c("Up in blood-connected" = "#D55E00", "Up in thymus-only" = "#0072B2", "n.s." = "grey70")) +
  ggplot2::labs(x = "log2FC (blood-connected / thymus-only GC)", y = "-log10 adj. p", color = NULL,
                title = "GC pseudobulk DE: blood-connected vs thymus-only") +
  ggplot2::theme_classic()
for (ext in c("pdf", "png")) ggplot2::ggsave(file.path(plot_dir, paste0("volcano.", ext)), volcano, width = 7, height = 6, dpi = 300)

save(res, fg, gc_meta, gc_cpm, file = file.path(out_dir, "gc_blood_connected_deg_results.RData"))
message("Wrote GC blood-connected pseudobulk DE outputs to: ", out_dir)
print(head(res, 15)); print(gc_meta[, c("gc_id","group","n_spots","n_blood_spots")])
