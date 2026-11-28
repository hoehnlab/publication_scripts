#!/usr/bin/env Rscript

# Supplementary Table 2: full Reactome GSEA for the blood-connected vs
# thymus-only eGC pseudobulk comparison (the complete set behind the curated
# GSEA panel of Figure 5). Reads the fgsea output from step 04, maps the leading-edge
# Entrez IDs back to gene symbols, tidies the columns, and writes the table.

suppressPackageStartupMessages({ library(data.table); library(AnnotationDbi); library(org.Hs.eg.db) })
repo <- Sys.getenv("ANALYSIS_ROOT")
in_csv  <- file.path(repo, "fig_5_mg/04_gc_pseudobulk_deg/analysis/reactome_fgsea.csv")
out_dir <- file.path(repo, "fig_5_mg/subfigures/supp/supp_table_2_blood_connected_egc_gsea/analysis")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

fg <- fread(in_csv)

# leadingEdge is a comma-joined list of Entrez IDs; map to symbols.
entrez2sym <- function(x) {
  ids <- strsplit(x, ",", fixed = TRUE)[[1]]
  ids <- ids[nzchar(ids)]
  if (!length(ids)) return("")
  sym <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, ids, "SYMBOL", "ENTREZID", multiVals = "first"))
  sym <- ifelse(is.na(sym), ids, sym)     # fall back to the Entrez id if unmapped
  paste(sym, collapse = ", ")
}
fg[, leading_edge_genes := vapply(leadingEdge, entrez2sym, character(1))]

tab <- fg[, .(
  pathway,
  gene_set_size = size,
  ES, NES,
  pvalue = pval,
  padj,
  leading_edge_genes
)][order(padj, -abs(NES))]

out_csv <- file.path(out_dir, "supplementary_table_2_blood_connected_egc_gsea.csv")
fwrite(tab, out_csv)
# xlsx too if a writer is available (nicer for sharing).
if (requireNamespace("writexl", quietly = TRUE)) {
  writexl::write_xlsx(as.data.frame(tab), sub("\\.csv$", ".xlsx", out_csv))
  message("wrote xlsx")
}
cat("Supplementary Table 2:", nrow(tab), "Reactome pathways ->\n  ", out_csv, "\n")
print(utils::head(tab[, .(pathway, NES, pvalue, padj)], 8)); cat("DONE_SUPP_T2\n")
