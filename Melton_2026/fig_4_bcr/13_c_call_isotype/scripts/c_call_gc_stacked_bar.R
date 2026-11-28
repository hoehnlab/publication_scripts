#!/usr/bin/env Rscript

# Isotype (c_call) composition of GC sequences: thymus (eGC) vs tonsil (GC).
# MULTI-SAMPLE SIRUP framework.
#
# Isotype is a per-sequence property (it varies within a clone through class
# switching), so the unit here is the GC-RESIDENT SEQUENCE: a BCR sequence that is
# observed in a GC (non-missing polygon_id). Each such sequence contributes its
# c_call (allele stripped, e.g. IGHG1*01 -> IGHG1). The stacked bar shows, within
# each tissue, the proportion of GC sequences of each isotype. A Fisher exact test
# compares the whole isotype distribution between tissues.
#
# MULTISAMPLE NOTE: this step has NO spatial distances. Pooling GC-resident
# sequences across the sections of a tissue is intentional and correct -- each of
# the two multisample objects holds exactly one tissue's sections, so reading each
# object and tagging its tissue gives one per-tissue pool.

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

output_dir <- isotype_dir

# Stacking order (genomic / switch order) and an isotype palette. Any observed
# isotype missing from the palette is filled grey.
isotype_order <- c("IGHM", "IGHD", "IGHG3", "IGHG1", "IGHA1",
                   "IGHG2", "IGHG4", "IGHE", "IGHA2")
isotype_colors <- c(
  IGHM  = "#3B4CC0", IGHD  = "#7B9FF9",
  IGHG3 = "#1B7837", IGHG1 = "#5AAE61", IGHG2 = "#A6DBA0", IGHG4 = "#D9F0D3",
  IGHA1 = "#B2182B", IGHA2 = "#EF8A62",
  IGHE  = "#762A83"
)

objects <- list(
  Thymus = thymus_object_rds,
  Tonsil = tonsil_object_rds
)

# --- gather GC-resident sequences and their c_call from each tissue object ----
seqs <- list()
sirup_objects <- list()
for (tissue_name in names(objects)) {
  message("c_call isotype object: ", tissue_name)

  sirup_objects[[tissue_name]] <- readSIRUP(objects[[tissue_name]])
  r <- getReceptors(sirup_objects[[tissue_name]], slot = "bcr")
  if (!"c_call" %in% names(r)) {
    warning("no c_call column in ", tissue_name); next
  }
  r <- r %>%
    filter(!is.na(polygon_id),                       # sequence is in a GC
           !is.na(c_call), nzchar(as.character(c_call)),
           grepl("^IGH", c_call))

  iso_gene <- sub("\\*.*$", "", as.character(r$c_call))  # strip allele; keeps first call
  seqs[[tissue_name]] <- tibble(
    tissue        = tissue_name,
    isotype       = iso_gene,
    isotype_class = case_when(
      iso_gene %in% c("IGHG1", "IGHG2", "IGHG3", "IGHG4") ~ "IgG",
      iso_gene %in% c("IGHA1", "IGHA2")                    ~ "IgA",
      iso_gene == "IGHM"                                   ~ "IgM",
      iso_gene == "IGHD"                                   ~ "IgD",
      iso_gene == "IGHE"                                   ~ "IgE",
      TRUE                                                 ~ iso_gene
    )
  )
}
gc_seqs <- bind_rows(seqs)

message("GC sequences with c_call: ",
        sum(gc_seqs$tissue == "Thymus"), " thymus, ",
        sum(gc_seqs$tissue == "Tonsil"), " tonsil")

# Class-level stacking order + palette.
class_order  <- c("IgM", "IgD", "IgG", "IgA", "IgE")
class_colors <- c(IgM = "#3B4CC0", IgD = "#7B9FF9", IgG = "#5AAE61",
                  IgA = "#B2182B", IgE = "#762A83")

levels_map <- list(
  gene  = list(col = "isotype",       order = isotype_order, colors = isotype_colors,
               legend = "Isotype (c_call)", title = "Isotype (c_call) of GC sequences",
               stem = "c_call_gc_stacked_bar"),
  class = list(col = "isotype_class", order = class_order,   colors = class_colors,
               legend = "Isotype class", title = "Isotype class of GC sequences",
               stem = "isotype_class_gc_stacked_bar")
)

usage_results <- list()
for (lv in names(levels_map)) {
  col <- levels_map[[lv]]$col

  usage <- gc_seqs %>%
    count(tissue, cat = .data[[col]], name = "n_seq") %>%
    complete(tissue, cat, fill = list(n_seq = 0)) %>%
    group_by(tissue) %>%
    mutate(prop = n_seq / sum(n_seq)) %>%
    ungroup()
  write_tsv(usage, file.path(output_dir, paste0(levels_map[[lv]]$stem, ".tsv")))

  tab <- usage %>%
    select(tissue, cat, n_seq) %>%
    pivot_wider(names_from = tissue, values_from = n_seq, values_fill = 0) %>%
    column_to_rownames("cat") %>%
    as.matrix()
  # OUTSIDE-OBJECT: fisher.test (no SIRUP method); exact with large workspace,
  # Monte-Carlo fallback.
  ft <- tryCatch(fisher.test(tab, workspace = 2e8),
                 error = function(e) fisher.test(tab, simulate.p.value = TRUE, B = 1e5))
  p_method <- if (grepl("simulated", ft$method)) "Monte Carlo" else "exact"
  p_lab <- paste0("Fisher's exact P = ", format(signif(ft$p.value, 3), trim = TRUE),
                  if (p_method == "Monte Carlo") " (Monte Carlo)" else "")

  obs <- intersect(levels_map[[lv]]$order, unique(usage$cat))
  obs <- c(obs, setdiff(unique(usage$cat), obs))  # append any extras
  pal <- levels_map[[lv]]$colors[obs]
  pal[is.na(pal)] <- "grey70"
  names(pal) <- obs

  n_lab <- usage %>% group_by(tissue) %>% summarise(n = sum(n_seq), .groups = "drop")
  tissue_labs <- setNames(paste0(n_lab$tissue, "\n(n=", n_lab$n, ")"), n_lab$tissue)

  usage <- usage %>%
    mutate(cat    = factor(cat, levels = obs),
           tissue = factor(tissue, levels = c("Thymus", "Tonsil")))

  plt <- ggplot(usage, aes(tissue, prop, fill = cat)) +
    geom_col(position = "fill", width = 0.7, colour = "white", linewidth = 0.15) +
    scale_fill_manual(values = pal, name = levels_map[[lv]]$legend) +
    scale_x_discrete(labels = tissue_labs) +
    scale_y_continuous(labels = scales::percent, expand = expansion(mult = c(0, 0.02))) +
    labs(x = NULL, y = "% of GC sequences",
         title = levels_map[[lv]]$title, subtitle = p_lab) +
    theme_bw(base_size = 8) +
    theme(panel.grid.major.x = element_blank())

  ggsave(file.path(output_dir, paste0(levels_map[[lv]]$stem, ".pdf")), plt, width = 3.2, height = 3.4)
  ggsave(file.path(output_dir, paste0(levels_map[[lv]]$stem, ".png")), plt, width = 3.2, height = 3.4, dpi = 300)

  usage_results[[lv]] <- list(usage = usage, p_value = ft$p.value, p_method = p_method)
  message(lv, ": ", p_lab, " [", p_method, "], categories: ", paste(obs, collapse = ", "))
}

# Store the (cross-tissue) results in each tissue's object and persist them.
for (tissue_name in names(sirup_objects)) {
  obj <- sirup_objects[[tissue_name]]
  obj <- setAnalysis(obj, "gc_isotype", usage_results)
  saveSIRUP(obj, file.path(output_dir, paste0(tolower(tissue_name), "_sirup_isotype.rds")))
}
