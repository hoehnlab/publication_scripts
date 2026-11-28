# Compare gene expression in ectopic MG thymus germinal centers with the
# Engblom tonsil germinal centers. SIRUP is used to retain only Visium spots
# inside the manually selected GC polygons. Raw Spatial counts are summed within
# each polygon so that every GC is one pseudobulk expression sample.
#
# Differential expression is performed with limma-voom while spatial sample is
# used as a blocking factor. This accounts for correlation among GC
# pseudobulks from the same spatial sample while comparing the thymic and tonsil
# samples across the included donors and studies.

library(data.table)
library(dplyr)
library(ggplot2)
library(Matrix)
library(Seurat)
library(AnnotationDbi)
library(edgeR)
library(fgsea)
library(limma)
library(org.Hs.eg.db)
library(statmod)

# -----------------------------------------------------------------------------
# Shared paths, sample manifest, and SIRUP
# -----------------------------------------------------------------------------

fig2_paths <- Sys.getenv("FIG2_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R"))
if (!file.exists(fig2_paths)) fig2_paths <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R")
source(fig2_paths)
load_sirup()

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------

out_dir <- fig2_analysis_dir("03_pseudobulk_deg_gsea")
plot_dir <- file.path(out_dir, "plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

expression_assay <- "Spatial"
counts_layer <- "counts"
minimum_total_count <- 10L
minimum_cpm_for_plotting <- 1
fold_change_pseudocount_cpm <- 0.5
fgsea_min_size <- 15L
fgsea_max_size <- 500L
save_gc_subset_objects <- FALSE
set.seed(20260715)

if (!requireNamespace("reactome.db", quietly = TRUE)) {
  stop(
    "The reactome.db package is required. Install it with ",
    "BiocManager::install(\"reactome.db\")."
  )
}

# -----------------------------------------------------------------------------
# Subset each spatial object to spots inside its GC polygons
# -----------------------------------------------------------------------------

# The subset objects need per-spot metadata that the shared manifest does not
# carry: the `slide` id (which feeds gc_id, the pseudobulk id, and the limma
# blocking factor) and the `donor`. Look these up by sample. `study`,
# `image_scale`, and `swap_coords` come straight from the manifest, and the GC
# tissue label is derived from the DEG `condition`.
slide_by_sample <- c(
  thymus_slice1    = "mg_thymus_slice1",
  thymus_slice2    = "mg_thymus_slice2",
  tonsil_12        = "engblom_tonsil_12",
  tonsil_16        = "engblom_tonsil_16",
  tonsil_17        = "engblom_tonsil_17",
  tonsil_21        = "engblom_tonsil_21",
  tonsil_31        = "engblom_tonsil_31",
  tonsil_32        = "engblom_tonsil_32",
  yasumizu_hp_1_1  = "yasumizu_hp_1_1",
  yasumizu_hp_2_1  = "yasumizu_hp_2_1",
  badosa_bcll_2_t  = "badosa_bcll_2_t",
  badosa_bcll_14_t = "badosa_bcll_14_t"
)
donor_by_sample <- c(
  thymus_slice1    = "51T002",
  thymus_slice2    = "51T002",
  tonsil_12        = "Tonsil2",
  tonsil_16        = "Tonsil2",
  tonsil_17        = "Tonsil2",
  tonsil_21        = "Tonsil2",
  tonsil_31        = "Tonsil2",
  tonsil_32        = "Tonsil2",
  yasumizu_hp_1_1  = "HP_1",
  yasumizu_hp_2_1  = "HP_2",
  badosa_bcll_2_t  = "BCLL-2-T",
  badosa_bcll_14_t = "BCLL-14-T"
)

gc_manifest <- gex_sample_manifest
gc_manifest$slide <- unname(slide_by_sample[gc_manifest$sample])
gc_manifest$donor <- unname(donor_by_sample[gc_manifest$sample])
gc_manifest$gc_tissue <- ifelse(
  gc_manifest$condition == "ectopic_thymus", "ectopic_thymic_gc", "tonsil_gc"
)

missing_polygons <- gc_manifest$polygon_path[!file.exists(gc_manifest$polygon_path)]
if (length(missing_polygons) > 0L) {
  stop(
    "Select and save the GC polygons before running this comparison:\n",
    paste(missing_polygons, collapse = "\n")
  )
}

# GC spots come from the two stored SIRUP objects. Region membership is read from
# the stored polygons via fig2_region_labels() (GC > medulla > cortex precedence),
# and the per-spot GC number is recovered from the primary polygon_id
# ("<sample>::gc_<N>"). gc_id is built as slide + "_gc_" + N, which groups the
# pseudobulks.
fig2_objects <- list(
  ectopic_thymic_gc = load_fig2_object("thymus"),
  tonsil_gc         = load_fig2_object("tonsil")
)

gc_objects <- vector("list", nrow(gc_manifest))
names(gc_objects) <- gc_manifest$slide
for (i in seq_len(nrow(gc_manifest))) {
  row <- gc_manifest[i, ]
  message("Subsetting ", row$label, " to selected GCs")

  obj <- fig2_objects[[row$gc_tissue]]
  seu <- getSpatial(obj, row$sample)
  lab <- fig2_region_labels(seu[[]])
  gc_cells <- colnames(seu)[!is.na(lab) & lab == "gc"]
  gc_object <- seu[, gc_cells]

  # GC number from the stored primary polygon_id "<sample>::gc_<N>"
  gc_object$polygon <- sub("^.*::gc_", "", as.character(gc_object$polygon_id))
  if (any(grepl("::", gc_object$polygon))) {
    stop("A GC spot's primary polygon_id is not a GC polygon in ", row$sample)
  }
  gc_object$slide <- row$slide
  gc_object$donor <- row$donor
  gc_object$tissue <- row$gc_tissue
  gc_object$gc_id <- paste0(gc_object$slide, "_gc_", gc_object$polygon)
  gc_object$study <- row$study

  gc_objects[[row$slide]] <- gc_object
  rm(seu, gc_object)
  gc()
}
rm(fig2_objects)

if (isTRUE(save_gc_subset_objects)) {
  saveRDS(gc_objects, file.path(out_dir, "gc_subset_seurat_objects.rds"))
}

gc_spot_metadata <- bind_rows(lapply(gc_objects, function(object) {
  object@meta.data %>%
    mutate(barcode = rownames(object@meta.data)) %>%
    dplyr::select(barcode, slide, donor, study, tissue, polygon, gc_id)
}))
fwrite(gc_spot_metadata, file.path(out_dir, "gc_spot_metadata.csv"))

gc_spot_summary <- gc_spot_metadata %>%
  count(tissue, donor, study, slide, polygon, gc_id, name = "n_spots") %>%
  arrange(tissue, donor, study, slide, polygon)
fwrite(gc_spot_summary, file.path(out_dir, "gc_spot_summary.csv"))

# -----------------------------------------------------------------------------
# Aggregate raw counts within each GC
# -----------------------------------------------------------------------------

missing_assay <- names(gc_objects)[
  !vapply(gc_objects, function(object) expression_assay %in% Assays(object), logical(1))
]
if (length(missing_assay) > 0L) {
  stop("The Spatial assay is missing from: ", paste(missing_assay, collapse = ", "))
}

common_genes <- Reduce(intersect, lapply(gc_objects, function(object) {
  rownames(SeuratObject::LayerData(
    object = object,
    assay = expression_assay,
    layer = counts_layer
  ))
}))
if (length(common_genes) == 0L) {
  stop("The GC-subset objects have no expression features in common.")
}

gc_counts <- lapply(gc_objects, function(object) {
  counts <- Seurat::AggregateExpression(
    object = object,
    assays = expression_assay,
    features = common_genes,
    group.by = "gc_id",
    return.seurat = FALSE,
    verbose = FALSE
  )[[expression_assay]]

  if (!setequal(rownames(counts), common_genes)) {
    stop("An aggregated count matrix does not contain the expected common genes.")
  }
  counts[common_genes, , drop = FALSE]
})
gc_counts <- do.call(cbind, gc_counts)
if (!identical(rownames(gc_counts), common_genes)) {
  stop("The combined pseudobulk count matrix is not ordered by common_genes.")
}

gc_pseudobulk_metadata <- gc_spot_summary %>%
  transmute(
    pseudobulk_id = gsub("_", "-", gc_id),
    tissue,
    donor,
    study,
    sample = slide,
    polygon,
    n_spots
  )
gc_pseudobulk_metadata <- gc_pseudobulk_metadata[
  match(colnames(gc_counts), gc_pseudobulk_metadata$pseudobulk_id),
  ,
  drop = FALSE
]
if (anyNA(gc_pseudobulk_metadata$pseudobulk_id)) {
  stop("Could not match every GC count column to its pseudobulk metadata.")
}

fwrite(
  data.frame(gene = rownames(gc_counts), as.data.frame(gc_counts), check.names = FALSE),
  file.path(out_dir, "gc_pseudobulk_counts.csv")
)
fwrite(gc_pseudobulk_metadata, file.path(out_dir, "gc_pseudobulk_metadata.csv"))

gc_library_sizes <- colSums(as.matrix(gc_counts))
if (any(gc_library_sizes == 0)) {
  stop(
    "One or more GC pseudobulks have zero total counts: ",
    paste(colnames(gc_counts)[gc_library_sizes == 0], collapse = ", ")
  )
}

dge <- edgeR::DGEList(counts = round(as.matrix(gc_counts)))
dge <- edgeR::calcNormFactors(dge, method = "TMM")
gc_cpm <- edgeR::cpm(dge, normalized.lib.sizes = TRUE)

normalization_factors <- data.frame(
  pseudobulk_id = rownames(dge$samples),
  library_size = dge$samples$lib.size,
  tmm_normalization_factor = dge$samples$norm.factors,
  effective_library_size = dge$samples$lib.size * dge$samples$norm.factors,
  stringsAsFactors = FALSE
) %>%
  left_join(gc_pseudobulk_metadata, by = "pseudobulk_id")
fwrite(
  normalization_factors,
  file.path(out_dir, "gc_pseudobulk_tmm_normalization_factors.csv")
)
fwrite(
  data.frame(gene = rownames(gc_cpm), as.data.frame(gc_cpm), check.names = FALSE),
  file.path(out_dir, "gc_pseudobulk_counts_per_million.csv")
)

# -----------------------------------------------------------------------------
# Differential expression with spatial sample blocking
# -----------------------------------------------------------------------------

samples_per_tissue <- gc_pseudobulk_metadata %>%
  distinct(tissue, sample) %>%
  count(tissue, name = "n_samples")
if (nrow(samples_per_tissue) != 2L || any(samples_per_tissue$n_samples < 2L)) {
  stop("At least two independent spatial samples are required in each tissue.")
}

keep_genes <- rowSums(as.matrix(gc_counts)) >= minimum_total_count &
  rowSums(as.matrix(gc_cpm) >= minimum_cpm_for_plotting) >= 2L
filtered_dge <- dge[keep_genes, , keep.lib.sizes = FALSE]
if (nrow(filtered_dge) == 0L) {
  stop("No genes passed the pseudobulk expression filters.")
}
filtered_dge <- edgeR::calcNormFactors(filtered_dge, method = "TMM")

thymus_columns <- gc_pseudobulk_metadata$pseudobulk_id[
  gc_pseudobulk_metadata$tissue == "ectopic_thymic_gc"
]
tonsil_columns <- gc_pseudobulk_metadata$pseudobulk_id[
  gc_pseudobulk_metadata$tissue == "tonsil_gc"
]
mean_thymus_cpm <- rowMeans(gc_cpm[, thymus_columns, drop = FALSE])
mean_tonsil_cpm <- rowMeans(gc_cpm[, tonsil_columns, drop = FALSE])

expression_comparison <- data.frame(
  gene = rownames(gc_cpm),
  ectopic_thymus_cpm = mean_thymus_cpm,
  tonsil_cpm = mean_tonsil_cpm,
  mean_log2_cpm = (
    log2(mean_thymus_cpm + 1) + log2(mean_tonsil_cpm + 1)
  ) / 2,
  log2_fc_tonsil_vs_ectopic_thymus = log2(
    (mean_tonsil_cpm + fold_change_pseudocount_cpm) /
      (mean_thymus_cpm + fold_change_pseudocount_cpm)
  ),
  stringsAsFactors = FALSE
)

gc_pseudobulk_metadata$tissue <- relevel(
  factor(gc_pseudobulk_metadata$tissue),
  ref = "tonsil_gc"   # tonsil = reference => +ve log2FC/stat = higher in ectopic thymic GC
)

mm <- model.matrix(~ tissue, data = gc_pseudobulk_metadata)

# Fit voom once (save.plot keeps the mean-variance trend for the PNG below).
voom_data <- limma::voom(filtered_dge, design = mm, save.plot = TRUE)
png(
  file.path(plot_dir, "voom_mean_variance_plot.png"),
  width = 1800,
  height = 1800,
  res = 300
)
plot(
  voom_data$voom.xy$x,
  voom_data$voom.xy$y,
  xlab = voom_data$voom.xy$xlab,
  ylab = voom_data$voom.xy$ylab,
  pch = 16,
  cex = 0.25
)
title("voom: Mean-variance trend")
lines(voom_data$voom.line, col = "red")
dev.off()

sample_correlation <- limma::duplicateCorrelation(
  voom_data,
  design = mm,
  block = gc_pseudobulk_metadata$sample
)
if (!is.finite(sample_correlation$consensus.correlation)) {
  stop("The within-sample correlation could not be estimated.")
}
fwrite(
  data.frame(
    model = "limma-voom with spatial sample blocking",
    normalization = "edgeR TMM",
    sample_block = "sample",
    consensus_correlation = sample_correlation$consensus.correlation
  ),
  file.path(out_dir, "differential_expression_model.csv")
)
fit <- limma::lmFit(
  voom_data,
  design = mm,
  block = gc_pseudobulk_metadata$sample,
  correlation = sample_correlation$consensus.correlation
)
fit <- limma::eBayes(fit, robust = TRUE)

tissue_coefficient <- grep("^tissue", colnames(mm), value = TRUE)
if (length(tissue_coefficient) != 1L) {
  stop("Could not identify the tonsil-versus-thymus tissue coefficient.")
}
limma_results <- limma::topTable(
  fit,
  coef = tissue_coefficient,
  number = Inf,
  sort.by = "P"
)

limma_results <- limma_results %>%
  as.data.frame() %>%
  mutate(
    gene = rownames(.),
    differential_method = "limma-voom with spatial sample blocking"
  ) %>%
  mutate(
    log2FC = logFC,
    mean_log_expression = AveExpr,
    stat = t,
    pvalue = P.Value,
    padj = adj.P.Val
  ) %>%
  dplyr::select(
    gene,
    log2FC,
    mean_log_expression,
    stat,
    pvalue,
    padj,
    B,
    differential_method
  )

gene_results <- expression_comparison %>%
  inner_join(limma_results, by = "gene") %>%
  arrange(padj, desc(abs(stat)))
gsea_statistic <- gene_results$stat
names(gsea_statistic) <- gene_results$gene

gsea_statistic <- gsea_statistic[is.finite(gsea_statistic)]
gsea_statistic <- sort(gsea_statistic, decreasing = TRUE)
gsea_statistic <- gsea_statistic[!duplicated(names(gsea_statistic))]

# Save all output so far
out <- list(
  gc_counts = gc_counts,
  gc_cpm = gc_cpm,
  normalization_factors = normalization_factors,
  gc_pseudobulk_metadata = gc_pseudobulk_metadata,
  expression_comparison = expression_comparison,
  limma_results = limma_results,
  gene_results = gene_results,
  gsea_statistic = gsea_statistic
)
save(out, file = file.path(out_dir, "gc_pseudobulk_expression_results.RData"))

# -----------------------------------------------------------------------------
# Reactome pathway analysis with fgsea
# -----------------------------------------------------------------------------

symbol_to_entrez <- AnnotationDbi::mapIds(
  org.Hs.eg.db::org.Hs.eg.db,
  keys = names(gsea_statistic),
  column = "ENTREZID",
  keytype = "SYMBOL",
  multiVals = "first"
)
reactome_ranking <- data.frame(
  entrez_id = unname(symbol_to_entrez),
  statistic = unname(gsea_statistic),
  stringsAsFactors = FALSE
) %>%
  filter(!is.na(entrez_id), is.finite(statistic)) %>%
  arrange(desc(abs(statistic))) %>%
  distinct(entrez_id, .keep_all = TRUE)
reactome_statistic <- reactome_ranking$statistic
names(reactome_statistic) <- reactome_ranking$entrez_id
reactome_statistic <- sort(reactome_statistic, decreasing = TRUE)

reactome_pathways <- fgsea::reactomePathways(names(reactome_statistic))
genes_in_reactome <- intersect(
  names(reactome_statistic),
  unique(unlist(reactome_pathways))
)
if (length(genes_in_reactome) < 100L) {
  stop(
    "Only ", length(genes_in_reactome),
    " ranked genes match Reactome Entrez IDs. Check the expression feature identifiers."
  )
}

fgsea_results <- fgsea::fgseaMultilevel(
  pathways = reactome_pathways,
  stats = reactome_statistic,
  minSize = fgsea_min_size,
  maxSize = fgsea_max_size
) %>%
  as.data.frame() %>%
  arrange(padj, desc(abs(NES)))
fgsea_results$leadingEdge <- vapply(fgsea_results$leadingEdge, paste, character(1), collapse = ",")
fgsea_results$ranking_method <- "limma-voom moderated t-statistic"

fwrite(fgsea_results, file.path(out_dir, "tonsil_vs_ectopic_thymus_gc_reactome_fgsea.csv"))
fwrite(
  fgsea_results %>% filter(!is.na(padj), padj < 0.05),
  file.path(out_dir, "tonsil_vs_ectopic_thymus_gc_reactome_fgsea_significant.csv")
)

# -----------------------------------------------------------------------------
# Summary plots
# -----------------------------------------------------------------------------

# Shared colours for the tonsil / ectopic-thymus direction scale.
direction_colors <- c(
  "Higher in tonsil GC" = "#0072B2",
  "Higher in ectopic thymic GC" = "#D55E00",
  "Similar" = "grey70"
)

# Save a ggplot as both PDF and PNG under the same base filename.
save_pdf_png <- function(plot, filename, dir, width, height, dpi = 300) {
  for (extension in c("pdf", "png")) {
    ggsave(
      file.path(dir, paste0(filename, ".", extension)),
      plot,
      width = width,
      height = height,
      dpi = dpi
    )
  }
}

gene_results <- gene_results %>%
  mutate(
    direction = case_when(
      log2FC >= 1 ~ "Higher in ectopic thymic GC",
      log2FC <= -1 ~ "Higher in tonsil GC",
      TRUE ~ "Similar"
    ),
    significant = !is.na(padj) & padj < 0.05 & abs(log2FC) >= 1
  )
fwrite(gene_results, file.path(out_dir, "tonsil_vs_ectopic_thymus_gc_gene_results.csv"))
fwrite(
  gene_results %>% filter(significant),
  file.path(out_dir, "tonsil_vs_ectopic_thymus_gc_significant_genes.csv")
)

label_genes <- bind_rows(
  gene_results %>%
    filter(direction == "Higher in ectopic thymic GC", pmax(tonsil_cpm, ectopic_thymus_cpm) >= minimum_cpm_for_plotting) %>%
    slice_max(log2FC, n = 10, with_ties = FALSE),
  gene_results %>%
    filter(direction == "Higher in tonsil GC", pmax(tonsil_cpm, ectopic_thymus_cpm) >= minimum_cpm_for_plotting) %>%
    slice_min(log2FC, n = 10, with_ties = FALSE)
)

expression_scatter <- gene_results %>%
  filter(pmax(tonsil_cpm, ectopic_thymus_cpm) >= minimum_cpm_for_plotting) %>%
  ggplot(aes(x = log2(ectopic_thymus_cpm + 1), y = log2(tonsil_cpm + 1), color = direction)) +
  geom_abline(slope = 1, intercept = 0, color = "grey50", linewidth = 0.4) +
  geom_point(alpha = 0.55, size = 1.2) +
  geom_text(
    data = label_genes,
    aes(label = gene),
    color = "black",
    size = 2.7,
    check_overlap = TRUE,
    vjust = -0.5
  ) +
  scale_color_manual(values = direction_colors) +
  labs(
    x = "Ectopic thymic GC expression (log2 CPM + 1)",
    y = "Tonsil GC expression (log2 CPM + 1)",
    color = NULL,
    title = "GC pseudobulk expression comparison"
  ) +
  theme_classic()

fold_change_plot <- gene_results %>%
  filter(pmax(tonsil_cpm, ectopic_thymus_cpm) >= minimum_cpm_for_plotting) %>%
  ggplot(aes(x = mean_log_expression, y = log2FC, color = direction)) +
  geom_hline(yintercept = 0, color = "grey50", linewidth = 0.4) +
  geom_point(alpha = 0.55, size = 1.2) +
  geom_text(
    data = label_genes,
    aes(label = gene),
    color = "black",
    size = 2.7,
    check_overlap = TRUE,
    vjust = -0.5
  ) +
  scale_color_manual(values = direction_colors) +
  labs(
    x = "Mean voom log2 expression",
    y = "Log2 fold change: tonsil GC / ectopic thymic GC",
    color = NULL,
    title = "GC pseudobulk differential gene expression"
  ) +
  theme_classic()

volcano_labels <- bind_rows(
  gene_results %>%
    filter(significant, log2FC > 0) %>%
    slice_min(padj, n = 10, with_ties = FALSE),
  gene_results %>%
    filter(significant, log2FC < 0) %>%
    slice_min(padj, n = 10, with_ties = FALSE)
)
volcano_plot <- gene_results %>%
  mutate(negative_log10_padj = -log10(pmax(padj, .Machine$double.xmin))) %>%
  ggplot(aes(x = log2FC, y = negative_log10_padj, color = direction)) +
  geom_hline(yintercept = -log10(0.05), color = "grey50", linewidth = 0.4, linetype = 2) +
  geom_vline(xintercept = c(-1, 1), color = "grey50", linewidth = 0.4, linetype = 2) +
  geom_point(alpha = 0.55, size = 1.2) +
  geom_text(
    data = volcano_labels %>% mutate(negative_log10_padj = -log10(pmax(padj, .Machine$double.xmin))),
    aes(label = gene),
    color = "black",
    size = 2.7,
    check_overlap = TRUE,
    vjust = -0.5
  ) +
  scale_color_manual(values = direction_colors) +
  labs(
    x = "Log2 fold change: tonsil GC / ectopic thymic GC",
    y = "-log10 adjusted p-value",
    color = NULL,
    title = "GC pseudobulk differential gene expression"
  ) +
  theme_classic()

top_pathways <- bind_rows(
  fgsea_results %>%
    filter(is.finite(NES), NES > 0) %>%
    slice_min(padj, n = 10, with_ties = FALSE),
  fgsea_results %>%
    filter(is.finite(NES), NES < 0) %>%
    slice_min(padj, n = 10, with_ties = FALSE)
) %>%
  mutate(pathway = reorder(pathway, NES))

reactome_plot <- ggplot(top_pathways, aes(x = NES, y = pathway, size = size, color = padj)) +
  geom_vline(xintercept = 0, color = "grey50", linewidth = 0.4) +
  geom_point(alpha = 0.9) +
  scale_color_viridis_c(option = "C", direction = -1, na.value = "grey70") +
  labs(
    x = "Normalized enrichment score\n(positive = enriched in tonsil GC)",
    y = NULL,
    size = "Gene set size",
    color = "Adjusted p-value",
    title = "Reactome pathway enrichment"
  ) +
  theme_classic()

save_pdf_png(expression_scatter, "gc_pseudobulk_expression_scatter", plot_dir, width = 7, height = 6)
save_pdf_png(fold_change_plot, "gc_pseudobulk_fold_change", plot_dir, width = 7, height = 6)
save_pdf_png(volcano_plot, "gc_pseudobulk_volcano", plot_dir, width = 7, height = 6)
save_pdf_png(reactome_plot, "gc_pseudobulk_reactome_fgsea", plot_dir, width = 8, height = 7)

# -----------------------------------------------------------------------------
# Prespecified immune and GC marker analysis
# -----------------------------------------------------------------------------

marker_sets <- list(
  "Endo" = c("PECAM1", "VWF"),
  "Neutrophils" = c("FCGR3A", "FCGR3B", "FUT4", "ITGAM", "ELANE", "AZU1", "KIT", "MPG"),
  "Neurons" = c("SNAP25", "SYT1"),
  "Neuroendocrine" = c("CHGA", "CHGB", "SCG2", "NCAM1"),
  "Fibro" = c("PDGFRA", "ADH1B", "FN1", "EGFL6", "COL1A1", "COL1A2", "VIM", "THY1", "PDPN", "FAP"),
  "Epi" = c("KRT8", "KRT18", "EPCAM", "CDH1", "KRT4"),
  "Mesen" = c("ACTA2", "TAGLN", "MYH11"),
  "TECs" = c("AIRE", "CCL25", "CCL19", "PSMB11", "KRT1", "KRT15", "KRT7", "IFI27", "CLDN4", "SDC4", "GABRA5", "NEFL", "MAP2", "SOX15", "TF", "CHRNA1"),
  "NK" = c("GNLY", "NKG7", "XCL1", "FOSB", "ZBTB16", "ZNF462", "GMZA", "STMN1"),
  "ILC" = c("SPINK2", "KLRB1"),
  "Adipocyte" = c("ADIPOQ", "LEP", "FABP4", "LPL", "PPARG"),
  "T Cells" = c(
    "PTPRC", "CD3E", "CD4", "CD8A", "IL4", "TRDC", "RTKN2", "CDK6", "IGLL1", "RAG1",
    "CD1B", "HMGB2", "TUBA1B", "GNG4", "ZNF683", "KLRK1", "ARMH1", "CHI3L1", "CD8B",
    "EOMES", "GZMK", "RGS1", "CCL4L2", "SATB1", "CCR9", "PRKD3", "NOG", "FOS", "GATA3",
    "CCR4", "NR4A1", "NFKBID", "MAF", "RORC", "TNFRSF4", "GZMH", "CST7", "CX3CR1",
    "FOXP3", "IKZF2", "CYTOR"
  ),
  "Tfh" = c("CXCR5", "PDCD1", "ICOS", "CD40L", "BTLA", "SLAMF1", "CD84"),
  "DC" = c("XCR1", "CLEC9A", "SIRPA", "FCER1A", "CLEC4C", "IL3RA", "BST2", "CR2", "CR1", "CD23", "MFGE8"),
  "Mono" = c("CD14", "S100A8", "CD52", "LYZ", "C1QB"),
  "Mac" = c("MAFB", "C1QC", "CD163", "MS4A7", "CSF1R"),
  "B" = c("MS4A1", "IGKC", "CD79A", "CD79B", "CD19", "AICDA", "CXCL13"),
  "RMB" = c("TNFRSF13B", "CD27", "CD24"),
  "atyp_MBC" = c("TBX21", "ITGAX", "FCRL4", "FCRL5", "IFI6", "IFI44L"),
  "naive_B" = c("TCL1A", "CCR7", "IGHM", "IGHD", "MME"),
  "isotypes" = c("IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2"),
  "plasma" = c("CD38", "FKBP11", "TRIB1", "SDC1", "XBP1", "IRF4", "SEC11C", "JCHAIN", "PRDM1"),
  "div" = c("MKI67", "CDK1"),
  "Breg" = c("IL10", "HAVCR1", "FCER2", "CD1D", "TGFb"),
  "antigen_pres" = c("HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "HLA-DQB1", "CD74", "CD80", "CD86", "ICOSLG")
)

marker_out_dir <- file.path(out_dir, "marker_genes")
marker_plot_dir <- file.path(marker_out_dir, "plots")
dir.create(marker_plot_dir, recursive = TRUE, showWarnings = FALSE)

marker_panel <- data.frame(
  marker_group = rep(names(marker_sets), lengths(marker_sets)),
  gene = unlist(marker_sets, use.names = FALSE),
  stringsAsFactors = FALSE
) %>%
  mutate(
    marker_group = factor(marker_group, levels = names(marker_sets)),
    available_in_spatial_assay = gene %in% rownames(gc_cpm)
  )
fwrite(marker_panel, file.path(marker_out_dir, "prespecified_marker_panel.csv"))

available_marker_genes <- unique(marker_panel$gene[marker_panel$available_in_spatial_assay])
if (length(available_marker_genes) == 0L) {
  stop("None of the prespecified marker genes were found in the Spatial assay.")
}

marker_cpm_wide <- data.table::as.data.table(
  t(as.matrix(gc_cpm[available_marker_genes, , drop = FALSE])),
  keep.rownames = "pseudobulk_id"
)
marker_expression <- data.table::melt(
  marker_cpm_wide,
  id.vars = "pseudobulk_id",
  variable.name = "gene",
  value.name = "cpm",
  variable.factor = FALSE
) %>%
  as.data.frame() %>%
  left_join(
    gc_pseudobulk_metadata %>% mutate(tissue = as.character(tissue)),
    by = "pseudobulk_id"
  ) %>%
  left_join(
    marker_panel %>% dplyr::select(marker_group, gene),
    by = "gene",
    relationship = "many-to-many"
  ) %>%
  mutate(
    marker_group = factor(marker_group, levels = names(marker_sets)),
    tissue = factor(
      tissue,
      levels = c("ectopic_thymic_gc", "tonsil_gc"),
      labels = c("Ectopic thymic GC", "Tonsil GC")
    ),
    log2_cpm = log2(cpm + 1),
    expressed = cpm >= minimum_cpm_for_plotting
  )
fwrite(marker_expression, file.path(marker_out_dir, "marker_expression_by_gc.csv"))

marker_expression_summary <- marker_expression %>%
  group_by(marker_group, gene, tissue) %>%
  summarise(
    mean_cpm = mean(cpm),
    median_cpm = median(cpm),
    mean_log2_cpm = mean(log2_cpm),
    percent_gcs_expressed = 100 * mean(expressed),
    n_gcs = n(),
    .groups = "drop"
  )
fwrite(
  marker_expression_summary,
  file.path(marker_out_dir, "marker_expression_summary_by_tissue.csv")
)

marker_de_results <- marker_panel %>%
  left_join(gene_results, by = "gene") %>%
  mutate(
    marker_de_status = case_when(
      significant & direction == "Higher in tonsil GC" ~ "Higher in tonsil GC",
      significant & direction == "Higher in ectopic thymic GC" ~ "Higher in ectopic thymic GC",
      available_in_spatial_assay & !is.na(log2FC) ~ "Not significant",
      TRUE ~ "Not tested"
    )
  )
fwrite(marker_de_results, file.path(marker_out_dir, "marker_differential_expression.csv"))
saveRDS(
  list(
    marker_panel = marker_panel,
    marker_expression = marker_expression,
    marker_expression_summary = marker_expression_summary,
    marker_de_results = marker_de_results
  ),
  file.path(marker_out_dir, "marker_analysis_results.rds")
)

marker_gene_levels <- rev(unique(marker_panel$gene))
marker_group_labels <- setNames(names(marker_sets), names(marker_sets))
marker_plot_height <- max(15, 0.13 * nrow(marker_panel))

marker_overview_plot <- marker_expression_summary %>%
  mutate(gene = factor(gene, levels = marker_gene_levels)) %>%
  ggplot(aes(
    x = tissue,
    y = gene,
    size = percent_gcs_expressed,
    color = mean_log2_cpm
  )) +
  geom_point() +
  facet_grid(
    marker_group ~ .,
    scales = "free_y",
    space = "free_y",
    switch = "y",
    labeller = labeller(marker_group = marker_group_labels)
  ) +
  scale_color_viridis_c(option = "C") +
  scale_size_continuous(range = c(1, 7), limits = c(0, 100)) +
  labs(
    x = NULL,
    y = NULL,
    size = paste0("GCs with CPM >= ", minimum_cpm_for_plotting, " (%)"),
    color = "Mean log2(CPM + 1)",
    title = "Marker gene expression across pseudobulked GCs"
  ) +
  theme_classic() +
  theme(
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text.y.left = element_text(angle = 0, hjust = 1),
    axis.text.x = element_text(angle = 25, hjust = 1)
  )

marker_de_plot <- marker_de_results %>%
  filter(!is.na(log2FC)) %>%
  mutate(
    gene = factor(gene, levels = marker_gene_levels),
    negative_log10_padj = -log10(pmax(padj, .Machine$double.xmin))
  ) %>%
  ggplot(aes(x = log2FC, y = gene, color = marker_de_status, size = negative_log10_padj)) +
  geom_vline(xintercept = 0, color = "grey60", linewidth = 0.4) +
  geom_point(alpha = 0.85) +
  facet_grid(
    marker_group ~ .,
    scales = "free_y",
    space = "free_y",
    switch = "y",
    labeller = labeller(marker_group = marker_group_labels)
  ) +
  scale_color_manual(values = c(
    "Higher in tonsil GC" = "#0072B2",
    "Higher in ectopic thymic GC" = "#D55E00",
    "Not significant" = "grey70"
  )) +
  scale_size_continuous(range = c(1.5, 6)) +
  labs(
    x = "Log2 fold change: tonsil GC / ectopic thymic GC",
    y = NULL,
    color = NULL,
    size = "-log10 adjusted p-value",
    title = "Differential expression of marker genes"
  ) +
  theme_classic() +
  theme(
    strip.placement = "outside",
    strip.background = element_blank(),
    strip.text.y.left = element_text(angle = 0, hjust = 1)
  )

save_pdf_png(marker_overview_plot, "marker_expression_overview", marker_plot_dir, width = 9, height = marker_plot_height)
save_pdf_png(marker_de_plot, "marker_differential_expression", marker_plot_dir, width = 9, height = marker_plot_height)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("GC pseudobulk comparison complete. Results are in ", normalizePath(out_dir))
