#!/usr/bin/env Rscript

# Supp. Fig. 5 analysis: the six largest blood-exported eGC clones, as a
# clone x compartment isotype table (the input for the pie-bubble panel). An
# exported eGC clone is a clone with >=1 spatial-thymus sequence inside an
# annotated GC polygon (eGC-resident) that is also present in blood (month 0 or
# 12). Clones are ranked by spatial-thymus sequence count (total as tiebreaker).
# Per sequence, isotype is sub-isotype in the spatial data (allele-level c_call)
# and C-family in bulk/blood.
#
# Reads the multisample object; writes a tidy long count table that the
# subfigures/supp render script turns into the figure.

suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
ms <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_5_mg/00_shared/scripts")
source(file.path(ms, "paths_ms.R")); devtools::load_all(sirup_path, quiet = TRUE)
out_dir <- fig5ms_analysis_dir("supp_05_exported_clone_bubble")
N_TOP <- 6L

ms_obj <- readSIRUP(mg_multisample_rds)

# Isotype helpers.
fam_of <- function(x) { toks <- regmatches(x, gregexpr("IGH[MDGAE]", x))
  vapply(toks, function(t){u<-unique(t); if(length(u)==1L) u else NA_character_}, character(1)) }
sub_of <- function(x) { toks <- regmatches(x, gregexpr("IGH[MDE]|IGH[GA][1-9]", x))
  vapply(toks, function(t){u<-unique(t); if(length(u)==1L) u else NA_character_}, character(1)) }
pretty_iso <- function(x) ifelse(is.na(x), NA_character_, sub("^IGH", "Ig", x))

# ---- pooled receptors + compartment ----
pooled <- as.data.frame(getReceptors(ms_obj, slot = "BCR")) %>%
  mutate(clone_id = as.character(clone_id), tissue_sample = as.character(tissue_sample),
         tissue_seq_id = as.character(tissue_seq_id),
         c_call = as.character(c_call), v_call = as.character(v_call)) %>%
  filter(!is.na(clone_id), nzchar(clone_id)) %>%
  mutate(compartment = case_when(
    tissue_sample %in% spatial_thymus_samples ~ "Spatial",
    tissue_sample %in% bulk_thymus_samples ~ "Bulk thymus",
    tissue_sample %in% blood_month0_samples ~ "Blood 0",
    tissue_sample %in% blood_month12_samples ~ "Blood 12", TRUE ~ NA_character_)) %>%
  filter(!is.na(compartment))
blood_clone_ids <- unique(pooled$clone_id[pooled$compartment %in% c("Blood 0", "Blood 12")])

# ---- GC membership (per-slice filterSample + in-object dominance) ----
sirup_objs <- lapply(ms_spatial_samples, function(sl) {
  so <- subsetSIRUP(ms_obj, sample_id = sl)
  setAnalysis(so, "gc_clonal_dominance", spatialCloneDominance(object = so, slot = "BCR"), validate = FALSE)
})
gc_seq_ids <- unique(unlist(lapply(sirup_objs, function(so) {
  region <- as.data.frame(getAnalysis(so, "gc_clonal_dominance")$region_spatial_ids) %>%
    transmute(barcode = as.character(spatial_id))
  as.data.frame(getReceptors(so, slot = "BCR")) %>%
    transmute(tissue_seq_id = as.character(tissue_seq_id), barcode = as.character(barcode_10x)) %>%
    inner_join(region, by = "barcode") %>% pull(tissue_seq_id)
})))
pooled$in_gc <- pooled$tissue_seq_id %in% gc_seq_ids
gc_clone_ids <- unique(pooled$clone_id[pooled$compartment == "Spatial" & pooled$in_gc])

# ---- the N largest exported eGC clones ----
exp_ids <- intersect(gc_clone_ids, blood_clone_ids)
pv <- pooled %>% filter(clone_id %in% exp_ids) %>% group_by(clone_id) %>%
  summarise(v_gene = names(sort(table(sub("\\*.*$", "", v_call)), decreasing = TRUE))[1],
            n_spatial = sum(compartment == "Spatial"), total_seqs = n(), .groups = "drop") %>%
  arrange(desc(n_spatial), desc(total_seqs))
message("exported eGC clones: ", nrow(pv), "; taking top ", N_TOP)
top <- head(pv, N_TOP) %>%
  mutate(rank = row_number(), display_label = paste0("Thy2-", rank + 1L, "  (", v_gene, ")"))

# ---- per clone x compartment x isotype counts ----
comp_lv <- c("Spatial", "Bulk thymus", "Blood 0", "Blood 12")
counts <- pooled %>% filter(clone_id %in% top$clone_id, compartment %in% comp_lv) %>%
  mutate(iso = ifelse(compartment == "Spatial", pretty_iso(sub_of(c_call)), pretty_iso(fam_of(c_call)))) %>%
  filter(!is.na(iso)) %>%
  count(clone_id, compartment, iso, name = "n") %>%
  left_join(top %>% select(clone_id, rank, display_label, v_gene, n_spatial, total_seqs), by = "clone_id") %>%
  group_by(clone_id, compartment) %>% mutate(compartment_total = sum(n)) %>% ungroup() %>%
  arrange(rank, factor(compartment, levels = comp_lv), iso)

write.csv(counts, file.path(out_dir, "exported_clone_isotype_counts.csv"), row.names = FALSE)
write.csv(top, file.path(out_dir, "exported_clone_order.csv"), row.names = FALSE)
cat("Wrote", nrow(counts), "clone x compartment x isotype rows for", nrow(top), "clones to\n  ", out_dir, "\n")
print(as.data.frame(top)); cat("DONE_SUPP5\n")
