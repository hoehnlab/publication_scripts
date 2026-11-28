#!/usr/bin/env Rscript
# Single global compositional test: does within-GC cell-type composition differ
# Thymus vs Tonsil? PERMANOVA (vegan::adonis2) on per-SECTION compositions
# (section = replicate, n = 4 thymus / 8 tonsil). Aitchison distance (CLR ->
# Euclidean) as primary; Bray-Curtis as a robustness check.
# Statistics: adonis2 Aitchison + Bray, betadisper, seed = 1, permutations = 9999.
suppressPackageStartupMessages({ library(data.table); library(dplyr); library(vegan) })
fig2_paths <- Sys.getenv("FIG2_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R"))
if (!file.exists(fig2_paths)) fig2_paths <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R")
source(fig2_paths)

out_dir <- fig2_analysis_dir("04_polygon_summaries")

comp <- fread(file.path(out_dir, "polygon_celltype_proportions.csv")) %>%
  as.data.frame() %>%
  mutate(celltype = collapse_other(celltype), pseudo = mean_proportion * n_spots) %>%
  group_by(sample, tissue, celltype) %>% summarize(pseudo = sum(pseudo), .groups = "drop") %>%
  group_by(sample) %>% mutate(prop = pseudo / sum(pseudo)) %>% ungroup()

mat <- comp %>% tidyr::pivot_wider(id_cols = c(sample, tissue), names_from = celltype,
                                   values_from = prop, values_fill = 0) %>% as.data.frame()
meta <- mat[, c("sample", "tissue")]
X <- as.matrix(mat[, setdiff(colnames(mat), c("sample", "tissue"))])
cat("Sections:", sum(meta$tissue == "Thymus"), "thymus,", sum(meta$tissue == "Tonsil"), "tonsil\n\n")

eps <- min(X[X > 0]) / 2
clr <- t(apply(X + eps, 1, function(v) log(v) - mean(log(v))))
d_ait <- dist(clr)
d_bray <- vegdist(X, method = "bray")

set.seed(1); a_ait <- adonis2(d_ait ~ tissue, data = meta, permutations = 9999)
set.seed(1); a_bray <- adonis2(d_bray ~ tissue, data = meta, permutations = 9999)
cat("=== PERMANOVA, Aitchison (CLR+Euclidean) ===\n"); print(a_ait)
cat("\n=== PERMANOVA, Bray-Curtis ===\n"); print(a_bray)
# dispersion check (PERMANOVA can be sensitive to unequal group spread)
cat("\n=== betadisper (Aitchison) homogeneity-of-dispersion p ===\n")
bd <- anova(betadisper(d_ait, meta$tissue)); print(bd)

# Persist the headline numbers so the figure build can annotate panel c without
# needing vegan on the cluster.
fwrite(data.frame(
  n_thymus = sum(meta$tissue == "Thymus"), n_tonsil = sum(meta$tissue == "Tonsil"),
  p_aitchison = a_ait$`Pr(>F)`[1], R2_aitchison = a_ait$R2[1],
  p_bray = a_bray$`Pr(>F)`[1], betadisper_p = bd$`Pr(>F)`[1]),
  file.path(out_dir, "permanova_composition_p.csv"))
