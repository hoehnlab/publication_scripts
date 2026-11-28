#!/usr/bin/env Rscript
# Supplementary Figure 4: heavy-chain V-gene usage of GC-resident BCR clones,
# thymus (eGC) vs tonsil (GC). Each clone is counted once (unit = tissue x
# clone_id, pooled over a tissue's sections); a clone is a "GC clone" if any of
# its sequences sits in an annotated GC. Bars show, within each tissue, the
# percent of that tissue's GC clones that use each V gene (full gene level, NOT
# aggregated by family). A Fisher exact test compares the whole usage
# distribution between tissues; its p-value is annotated on the panel.
#
# Reads gc_clones_v_call.tsv produced by supp_04_v_gene_usage; this script only
# recomputes the usage table + Fisher p and draws the figure (the compute step
# writes the table, this plot script makes the figure).
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(tibble); library(readr)
  library(ggplot2); library(cowplot)
})

paths_file <- Sys.getenv("MS_FIG3_PATHS",
  file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R"))
if (!file.exists(paths_file)) paths_file <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R")
source(paths_file)

# Figure 4 tissue palette (matches build_fig4_panels.R).
tissue_colors <- c(Thymus = "#7B3294", Tonsil = "#008837")

in_tsv  <- file.path(vgene_dir, "gc_clones_v_call.tsv")
out_dir <- file.path(new_subfigure_dir, "supp", "supp_4_v_gene_usage", "analysis")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

clones <- read_tsv(in_tsv, show_col_types = FALSE) %>%
  mutate(tissue = factor(tissue, levels = c("Thymus", "Tonsil")))
message("GC clones: ", sum(clones$tissue == "Thymus"), " thymus, ",
        sum(clones$tissue == "Tonsil"), " tonsil")

# One usage panel for a given V-call level (v_gene or v_family). Usage is the
# percent of each tissue's GC clones using a category; the Fisher exact test is
# recomputed here from the clone counts (exact where FEXACT fits, Monte Carlo
# fallback otherwise), exactly as the compute step does.
usage_panel <- function(level_col, title) {
  usage <- clones %>%
    count(tissue, gene = .data[[level_col]], name = "n_clones") %>%
    complete(tissue, gene, fill = list(n_clones = 0)) %>%
    group_by(tissue) %>% mutate(pct = 100 * n_clones / sum(n_clones)) %>% ungroup()

  tab <- usage %>% select(tissue, gene, n_clones) %>%
    pivot_wider(names_from = tissue, values_from = n_clones, values_fill = 0) %>%
    column_to_rownames("gene") %>% as.matrix()
  ft <- tryCatch(fisher.test(tab, workspace = 2e8),
                 error = function(e) fisher.test(tab, simulate.p.value = TRUE, B = 1e5))
  mc <- grepl("simulated", ft$method)
  p_lab <- paste0("P = ", format(signif(ft$p.value, 3), trim = TRUE))
  message(level_col, ": ", p_lab, if (mc) " (Monte Carlo)" else "", ", ", nrow(tab), " categories")

  gene_order <- usage %>% group_by(gene) %>% summarise(tot = sum(pct), .groups = "drop") %>%
    arrange(desc(tot)) %>% pull(gene)
  usage <- usage %>% mutate(gene = factor(gene, levels = gene_order))
  x_leg <- 0.945 * nlevels(usage$gene)   # right side, centred under the in-panel legend
  # place the p-value a bit below the top-right legend (legend tops at ~0.95 npc);
  # ~0.72 of the panel height sits just under it regardless of the y-scale.
  y_leg <- 0.72 * max(usage$pct) * 1.05

  ggplot(usage, aes(gene, pct, fill = tissue)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.72) +
    annotate("text", x = x_leg, y = y_leg, label = p_lab, size = 2.5, hjust = 0.5, colour = "black") +
    scale_fill_manual(values = tissue_colors, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
    labs(x = NULL, y = "% of GC clones", title = title) +
    theme_bw(base_size = 8) +
    theme(text = element_text(colour = "black"),
          plot.title = element_text(colour = "black", size = 9, hjust = 0.5),
          axis.text = element_text(colour = "black", size = 7),
          axis.text.x = element_text(colour = "black", size = 7, angle = 45, hjust = 1),
          axis.title = element_text(colour = "black", size = 7),
          legend.text = element_text(colour = "black", size = 6),
          panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          legend.position = c(0.99, 0.95), legend.justification = c(1, 1),
          legend.background = element_rect(fill = alpha("white", 0.6), colour = NA))
}

supp <- usage_panel("v_gene", "V gene usage")

ggsave(file.path(out_dir, "supp_4_v_gene_usage.pdf"), supp,
       width = 10, height = 3.6, device = grDevices::cairo_pdf)
ggsave(file.path(out_dir, "supp_4_v_gene_usage.png"), supp,
       width = 10, height = 3.6, dpi = 300, bg = "white")
cat("\nWrote supp_4_v_gene_usage.{pdf,png} to", out_dir, "\n")
