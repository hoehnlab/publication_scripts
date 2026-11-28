#!/usr/bin/env Rscript
# Supplementary Table 1: full Reactome GSEA results, tonsil GCs vs thymic eGCs.
#
# Cleans the fgsea output (03_pseudobulk_deg_gsea) into a publication-ready table:
# readable column names, a direction column (which tissue the pathway is enriched
# in), a significance flag, and leading-edge genes mapped from Entrez IDs back to
# HGNC symbols. Writes CSV (+ XLSX if a writer is available).
#
# Ranking for the GSEA was the limma-voom moderated t-statistic (thymic eGC vs
# tonsil GC), so NES > 0 = enriched in thymic eGCs, NES < 0 = enriched in tonsil GCs.
suppressPackageStartupMessages({
  library(data.table); library(AnnotationDbi); library(org.Hs.eg.db)
})

repo_dir <- Sys.getenv("ANALYSIS_ROOT")
in_csv  <- file.path(repo_dir, "fig_2_gex", "03_pseudobulk_deg_gsea",
                     "analysis", "tonsil_vs_ectopic_thymus_gc_reactome_fgsea.csv")
out_dir <- file.path(repo_dir, "fig_2_gex", "subfigures", "supp",
                     "supp_table_1_gsea", "analysis")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

g <- fread(in_csv)

# Map a comma-separated Entrez-ID leadingEdge string to "SYM1, SYM2, ..." symbols.
entrez_to_symbols <- function(ids_str) {
  ids <- trimws(strsplit(ids_str, ",", fixed = TRUE)[[1]])
  ids <- ids[nzchar(ids)]
  if (length(ids) == 0) return("")
  sym <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db, keys = ids,
           column = "SYMBOL", keytype = "ENTREZID", multiVals = "first"))
  sym <- ifelse(is.na(sym), ids, sym)   # fall back to the Entrez ID if unmapped
  paste(sym, collapse = ", ")
}
g[, leading_edge_symbols := vapply(leadingEdge, entrez_to_symbols, character(1))]

tab <- data.table(
  Pathway            = g$pathway,
  Enriched_in        = ifelse(g$NES > 0, "Thymic eGC", "Tonsil GC"),
  NES                = round(g$NES, 3),
  ES                 = round(g$ES, 3),
  p_value            = signif(g$pval, 3),
  FDR_BH             = signif(g$padj, 3),
  Significant        = g$padj < 0.05,
  Set_size           = g$size,
  Leading_edge_genes = g$leading_edge_symbols
)
setorder(tab, -NES)   # most thymic-eGC-enriched first, most tonsil-GC-enriched last

csv_out <- file.path(out_dir, "Supplementary_Table_1_GSEA_tonsil_vs_thymic_eGC.csv")
fwrite(tab, csv_out)
message("wrote ", csv_out, " (", nrow(tab), " pathways, ", sum(tab$Significant), " significant)")

if (requireNamespace("writexl", quietly = TRUE)) {
  xlsx_out <- sub("\\.csv$", ".xlsx", csv_out)
  writexl::write_xlsx(list(`GSEA tonsil vs thymic eGC` = as.data.frame(tab)), xlsx_out)
  message("wrote ", xlsx_out)
} else if (requireNamespace("openxlsx", quietly = TRUE)) {
  xlsx_out <- sub("\\.csv$", ".xlsx", csv_out)
  openxlsx::write.xlsx(as.data.frame(tab), xlsx_out, sheetName = "GSEA tonsil vs thymic eGC")
  message("wrote ", xlsx_out)
} else {
  message("no writexl/openxlsx available; wrote CSV only")
}
