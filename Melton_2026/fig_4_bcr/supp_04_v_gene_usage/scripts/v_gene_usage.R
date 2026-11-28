#!/usr/bin/env Rscript

# V gene usage of GC-resident BCR clones: thymus (eGC) vs tonsil (GC).
#
# Each clone is counted ONCE. clone_id is pooled per tissue (the same clone_id can
# appear in several sections of one tissue and is the same clone), so the unit is
# the (tissue, clone_id) pair. A clone is a "GC clone" if at least one of its
# sequences is observed in a GC (non-missing polygon_id).
#
# This step has NO spatial distances. Pooling GC-resident receptors across the
# sections of a tissue is intentional and correct -- each of the two objects
# already holds exactly one tissue's sections, so reading each object and tagging
# its tissue gives the per-tissue pool.
#
# Bars show, within each tissue, the percentage of that tissue's GC clones that
# use each V gene. A Fisher exact test compares the whole usage distribution
# between tissues; its p-value is annotated on the plot. The analysis is run at
# two levels: V gene (allele stripped, e.g. IGHV1-18) and V gene family (IGHV1).

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(readr)
  library(ggplot2)
})

paths_file <- Sys.getenv("MS_FIG3_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R"))
if (!file.exists(paths_file)) paths_file <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R")
source(paths_file)
if (identical(Sys.getenv("SIRUP_INSTALLED", ""), "1")) library(SIRUP) else devtools::load_all(sirup_path, quiet = TRUE)
set.seed(74727L)  # reproducibility seed (SIRUP)

output_dir <- vgene_dir

# Tissue palette.
tissue_colors <- c(Thymus = "#7B3294", Tonsil = "#008837")

objects <- list(
  Thymus = thymus_object_rds,
  Tonsil = tonsil_object_rds
)

# --- gather clone_id, v_call and GC membership from each tissue object ---------
seqs <- list()
sirup_objects <- list()
for (tissue_name in names(objects)) {
  message("V gene usage object: ", tissue_name)

  sirup_objects[[tissue_name]] <- readSIRUP(objects[[tissue_name]])
  r <- getReceptors(sirup_objects[[tissue_name]], slot = "bcr")
  r <- r %>%
    filter(!is.na(clone_id), nzchar(as.character(clone_id)),
           !is.na(v_call), grepl("^IGHV", v_call))

  seqs[[tissue_name]] <- tibble(
    tissue    = tissue_name,
    clone_id  = as.character(r$clone_id),
    v_call    = as.character(r$v_call),
    in_gc_seq = !is.na(r$polygon_id)
  )
}
all_seqs <- bind_rows(seqs)

# --- one row per clone (pooled per tissue); keep GC clones only -------------
# A clone's V call is the most common v_call among its sequences (clones are
# V/J-defined, so this is stable; the mode just breaks rare allele ties).
clones <- all_seqs %>%
  group_by(tissue, clone_id) %>%
  summarise(
    in_gc  = any(in_gc_seq),
    v_call = names(sort(table(v_call), decreasing = TRUE))[1],
    .groups = "drop"
  ) %>%
  filter(in_gc) %>%
  mutate(
    v_gene   = sub("\\*.*$", "", v_call),  # strip allele:  IGHV1-18*01 -> IGHV1-18
    v_family = sub("-.*$", "", v_gene)     # strip gene:     IGHV1-18    -> IGHV1
  )

message("GC clones: ",
        sum(clones$tissue == "Thymus"), " thymus, ",
        sum(clones$tissue == "Tonsil"), " tonsil")
write_tsv(clones, file.path(output_dir, "gc_clones_v_call.tsv"))

# --- per level: usage %, Fisher exact test, dodged bar plot -----------------
levels_map <- list(
  gene   = list(col = "v_gene",   title = "V gene usage of GC clones",        file = "v_gene_usage",   width = 10),
  family = list(col = "v_family", title = "V gene family usage of GC clones", file = "v_family_usage", width = 4.5)
)

usage_results <- list()
for (lv in names(levels_map)) {
  col   <- levels_map[[lv]]$col
  title <- levels_map[[lv]]$title
  stem  <- levels_map[[lv]]$file

  usage <- clones %>%
    count(tissue, gene = .data[[col]], name = "n_clones") %>%
    complete(tissue, gene, fill = list(n_clones = 0)) %>%
    group_by(tissue) %>%
    mutate(pct = 100 * n_clones / sum(n_clones)) %>%
    ungroup()

  # Contingency table (gene x tissue) of clone counts for the Fisher test.
  tab <- usage %>%
    select(tissue, gene, n_clones) %>%
    pivot_wider(names_from = tissue, values_from = n_clones, values_fill = 0) %>%
    column_to_rownames("gene") %>%
    as.matrix()

  # OUTSIDE-OBJECT: fisher.test (no SIRUP method). Try the true exact test with a
  # large workspace; fall back to a Monte Carlo estimate if the table is too large
  # for FEXACT.
  ft <- tryCatch(
    fisher.test(tab, workspace = 2e8),
    error = function(e) fisher.test(tab, simulate.p.value = TRUE, B = 1e5)
  )
  p_method <- if (grepl("simulated", ft$method)) "Monte Carlo" else "exact"
  p_lab <- paste0("Fisher's exact P = ", format(signif(ft$p.value, 3), trim = TRUE),
                  if (p_method == "Monte Carlo") " (Monte Carlo)" else "")

  # Order the x-axis by combined usage (most-used genes first).
  gene_order <- usage %>%
    group_by(gene) %>%
    summarise(tot = sum(pct), .groups = "drop") %>%
    arrange(desc(tot)) %>%
    pull(gene)
  usage <- usage %>%
    mutate(gene   = factor(gene, levels = gene_order),
           tissue = factor(tissue, levels = c("Thymus", "Tonsil")))

  plt <- ggplot(usage, aes(gene, pct, fill = tissue)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.72) +
    scale_fill_manual(values = tissue_colors, name = NULL) +
    labs(x = NULL, y = "% of GC clones", title = title, subtitle = p_lab) +
    theme_bw(base_size = 8) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid.major.x = element_blank(),
      legend.position = "top"
    )

  ggsave(file.path(output_dir, paste0(stem, ".pdf")), plt,
         width = levels_map[[lv]]$width, height = 3.4)
  ggsave(file.path(output_dir, paste0(stem, ".png")), plt,
         width = levels_map[[lv]]$width, height = 3.4, dpi = 300)
  write_tsv(usage, file.path(output_dir, paste0(stem, ".tsv")))

  usage_results[[lv]] <- list(usage = usage, p_value = ft$p.value, p_method = p_method)
  message(lv, ": ", p_lab, " [", p_method, "], ", length(gene_order), " ", lv, " categories")
}

# Store the (cross-tissue) results in each tissue's object and persist them.
for (tissue_name in names(sirup_objects)) {
  obj <- sirup_objects[[tissue_name]]
  obj <- setAnalysis(obj, "gc_clones_v_call", clones)
  obj <- setAnalysis(obj, "v_gene_usage", usage_results)
  saveSIRUP(obj, file.path(output_dir, paste0(tolower(tissue_name), "_sirup_vgene.rds")))
}
