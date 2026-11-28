#!/usr/bin/env Rscript
# Which GCs export clones to blood: per GC, fraction of touching spatial clones
# also found in blood. Clone ids + GC membership both come from the
# multi-sample SIRUP object.
suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })
ms <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_5_mg/00_shared/scripts")
source(file.path(ms, "paths_ms.R")); devtools::load_all(sirup_path, quiet = TRUE); source(file.path(ms, "ms_helpers.R"))
out_dir <- fig5ms_analysis_dir("03_gc_exporters")
obj <- readSIRUP(mg_multisample_rds)

# tissue_seq_id -> gc ("<slice label> GC<n>") for spots inside GC polygons.
gc_spot_map <- ms_gc_sequences(obj) %>%
  transmute(tissue_seq_id, gc = paste0(mg_sample_label(sample), " GC", polygon)) %>%
  distinct(tissue_seq_id, .keep_all = TRUE)

pooled <- ms_receptors(obj) %>%
  mutate(clone_id = as.character(clone_id), tissue_sample = as.character(tissue_sample),
         tissue_seq_id = as.character(tissue_seq_id)) %>%
  filter(!is.na(clone_id), nzchar(clone_id)) %>%
  mutate(source_group = case_when(
    tissue_sample %in% spatial_thymus_samples ~ "spatial_thymus",
    tissue_sample %in% bulk_thymus_samples ~ "bulk_thymus",
    tissue_sample %in% blood_month0_samples ~ "blood_month0",
    tissue_sample %in% blood_month12_samples ~ "blood_month12", TRUE ~ NA_character_)) %>%
  filter(!is.na(source_group))

blood_clone_ids <- unique(pooled$clone_id[pooled$source_group %in% c("blood_month0", "blood_month12")])
clone_gc <- pooled %>% filter(source_group == "spatial_thymus") %>%
  inner_join(gc_spot_map, by = "tissue_seq_id") %>% distinct(clone_id, gc) %>%
  mutate(reaches_blood = clone_id %in% blood_clone_ids)
gc_export <- clone_gc %>% group_by(gc) %>%
  summarise(n_clones = n_distinct(clone_id),
            n_blood_connected = n_distinct(clone_id[reaches_blood]),
            frac_exported = n_blood_connected / n_clones, .groups = "drop") %>%
  arrange(desc(frac_exported), desc(n_clones))
write.csv(clone_gc, file.path(out_dir, "clone_gc_membership.csv"), row.names = FALSE)
write.csv(gc_export, file.path(out_dir, "gc_export_summary.csv"), row.names = FALSE)
print(gc_export); cat("DONE_05\n")
