#!/usr/bin/env Rscript

# GC membership of expanded clones (panel j), MULTI-SAMPLE SIRUP framework.
# For each expanded clone (>= 2 sequences in its SECTION) count how
# many distinct GC polygons it occupies and classify it as:
#   no_gc     -- no sequence falls in any GC
#   single_gc -- all GC-resident sequences are in one GC
#   multi_gc  -- GC-resident sequences span >= 2 GCs
#
# MULTISAMPLE SPATIAL-CRITICAL: the unit is the (sample, clone_id) pair, so a
# clone that appears in two sections is counted once PER SECTION. polygon_id is
# globally unique / section-tagged, so n_distinct(polygon_id) within a (sample,
# clone) group only ever counts GCs in that one section.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

paths_file <- Sys.getenv("MS_FIG3_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R"))
if (!file.exists(paths_file)) paths_file <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R")
source(paths_file)
if (identical(Sys.getenv("SIRUP_INSTALLED", ""), "1")) library(SIRUP) else devtools::load_all(sirup_path, quiet = TRUE)
set.seed(74727L)  # reproducibility seed (SIRUP)

output_dir <- multi_gc_dir
min_seqs <- 2L  # "expanded" clone definition

objects <- list(
  thymus = list(rds = thymus_object_rds, tissue = "thymus"),
  tonsil = list(rds = tonsil_object_rds, tissue = "tonsil")
)

membership <- list()
for (nm in names(objects)) {
  tissue_name <- objects[[nm]]$tissue
  message("GC membership object: ", nm)

  sirup_object <- readSIRUP(objects[[nm]]$rds)
  receptors <- getReceptors(sirup_object, slot = "bcr")
  if (!all(c("sample", "clone_id", "polygon_id") %in% names(receptors))) next

  memb <- receptors %>%
    filter(!is.na(clone_id), nzchar(as.character(clone_id))) %>%
    group_by(sample, clone_id) %>%      # (sample, clone) is the unit -> per section
    summarise(
      n_seq = n(),
      n_spots = n_distinct(barcode_10x),       # distinct spatial locations in this section
      n_gc_seq = sum(!is.na(polygon_id)),
      n_gcs = n_distinct(polygon_id[!is.na(polygon_id)]),
      .groups = "drop"
    ) %>%
    filter(n_seq >= min_seqs) %>%
    mutate(
      tissue = tissue_name,
      category = case_when(
        n_gcs == 0 ~ "no_gc",
        n_gcs == 1 ~ "single_gc",
        TRUE ~ "multi_gc"
      )
    )

  # Store the per-object membership table in the object and persist it.
  sirup_object <- setAnalysis(sirup_object, "clone_gc_membership", memb)
  saveSIRUP(sirup_object, file.path(output_dir, paste0(nm, "_sirup_gc_membership.rds")))
  membership[[nm]] <- memb
}

clone_gc_membership <- bind_rows(membership) %>%
  select(tissue, sample, clone_id, n_seq, n_spots, n_gc_seq, n_gcs, category)
write_tsv(clone_gc_membership, file.path(output_dir, "clone_gc_membership.tsv"))

# Convenience: per-tissue category proportions (panel j reads this or recomputes).
category_summary <- clone_gc_membership %>%
  count(tissue, category, name = "n_clones") %>%
  group_by(tissue) %>%
  mutate(proportion = n_clones / sum(n_clones)) %>%
  ungroup()
write_tsv(category_summary, file.path(output_dir, "clone_gc_category_summary.tsv"))
print(as.data.frame(category_summary))

# Proportion of EXPANDED GC clones (>= 1 GC-resident sequence and >= 2 distinct
# spatial locations) that span multiple GCs, per tissue, with a Fisher exact test
# of thymus vs tonsil. This is the statistic shown in the Fig. 4h "Prop. multi-GCs"
# panel and quoted in the text.
expanded_gc <- clone_gc_membership %>%
  filter(n_gc_seq >= 1, n_spots >= 2) %>%
  mutate(multi = n_gcs >= 2)
expanded_multi_gc_summary <- expanded_gc %>%
  group_by(tissue) %>%
  summarise(n_expanded_gc = n(), n_multi = sum(multi),
            prop_multi = n_multi / n_expanded_gc, .groups = "drop")
fisher_tab <- expanded_multi_gc_summary %>%
  transmute(tissue, multi = n_multi, single = n_expanded_gc - n_multi) %>%
  tibble::column_to_rownames("tissue") %>% as.matrix() %>% t()
fisher_res <- fisher.test(fisher_tab)
expanded_multi_gc_summary$fisher_p <- fisher_res$p.value
write_tsv(expanded_multi_gc_summary, file.path(output_dir, "expanded_multi_gc_summary.tsv"))
cat("Expanded-GC multi-GC proportion (>=1 GC seq, >=2 spots):\n")
print(as.data.frame(expanded_multi_gc_summary))
cat("Fisher exact P (thymus vs tonsil) =", signif(fisher_res$p.value, 3),
    "| OR =", signif(fisher_res$estimate, 3), "\n")

message("Wrote GC membership for ", nrow(clone_gc_membership), " expanded (sample, clone) units to ", output_dir)
