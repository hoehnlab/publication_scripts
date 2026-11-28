#!/usr/bin/env Rscript

# Format MG eGC clones for the TyCHE analysis, from the UMI multi-sample
# SIRUP object (fig_5_mg). Two clone sets are written:
#   1. spatial-only eGC clones with >= 5 GC B cells (sequences inside a GC
#      polygon), collapsed -> tyche_f_clones_collapsed.rds
#   2. eGC clones (>= 1 GC B cell) that are also seen in blood at month 0 or 12,
#      across all compartments, collapsed and down-sampled -> tyche_f_clones_bulk_ds.rds
#
# Multi-sample port: the pre-multisample version read two per-slice SHM objects
# plus a separate pooled-clone file. Here a single object holds every compartment
# in one combined, chimera-filtered, germline-reconstructed receptor table, and
# getReceptors() already carries barcode_10x and polygon_id (GC membership), so no
# per-slice objects or join are needed.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(dowser)
  library(alakazam)
})

fig5_paths <- Sys.getenv("FIG5_MG_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_5_mg/00_shared/scripts/paths_ms.R"))
source(fig5_paths)
devtools::load_all(sirup_path, quiet = TRUE)

output_dir <- file.path(fig5ms_dir, "07_tyche", "analysis")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(20260805)

# Load in the data
ms_obj <- readSIRUP(mg_multisample_rds)

# Get BCRs that sit in a polygon
pooled_clones <- as.data.frame(getReceptors(ms_obj, slot = "BCR")) %>%
  select(-starts_with("polygon_mg")) %>%
  mutate(
    clone_id = as.character(clone_id),
    tissue_sample = as.character(tissue_sample),
    tissue_seq_id = as.character(tissue_seq_id),
    barcode_10x = as.character(barcode_10x),
    polygon_id = as.character(polygon_id)
  ) %>%
  filter(!is.na(clone_id), nzchar(clone_id)) %>%
  mutate(
    source_group = case_when(
      tissue_sample %in% spatial_thymus_samples ~ "spatial_thymus",
      tissue_sample %in% bulk_thymus_samples ~ "bulk_thymus",
      tissue_sample %in% blood_month0_samples ~ "blood_month0",
      tissue_sample %in% blood_month12_samples ~ "blood_month12",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(source_group))

# ---------------------------------------------------------------------------
# 1. Spatial eGC clones with >= 5 GC B cells
# ---------------------------------------------------------------------------
tyche_clones <- pooled_clones %>%
  filter(tissue_sample %in% spatial_thymus_samples) %>%
  mutate(cell_type = ifelse(!is.na(polygon_id), "GC", "other"))

gc_clones <- tyche_clones %>%
  group_by(clone_id) %>% summarize(n_gcb = sum(cell_type == "GC"), .groups = "drop") %>%
  filter(n_gcb > 0) %>% arrange(desc(n_gcb))
message("total spatial GC B cells: ", sum(tyche_clones$cell_type == "GC"))
message("clones with >= 5 GC B cells: ", sum(gc_clones$n_gcb >= 5))
gc_clones_geq_5 <- gc_clones %>% filter(n_gcb >= 5) %>% pull(clone_id)

tyche_clones <- tyche_clones %>% filter(clone_id %in% gc_clones_geq_5)
tyche_clones$polygon_id <- ifelse(is.na(tyche_clones$polygon_id), "other", tyche_clones$polygon_id)

tyche_f_clones_collapsed <- formatClones(
  tyche_clones,
  id = "tissue_seq_id",
  traits = c("tissue_sample", "cell_type", "clone_id", "polygon_id"),
  collapse = TRUE
)
saveRDS(tyche_f_clones_collapsed, file = file.path(output_dir, "tyche_f_clones_collapsed_spatial_only.rds"))
message("wrote tyche_f_clones_collapsed_spatial_only.rds (", nrow(tyche_f_clones_collapsed), " clones)")

# Find prop of clones in GC
gc_props <- lapply(tyche_f_clones_collapsed$data, function(dat){
  sum(dat@data$cell_type == "GC") / nrow(dat@data)
}) %>% unlist()
gc_counts <- lapply(tyche_f_clones_collapsed$data, function(dat){
  sum(dat@data$cell_type == "GC") 
}) %>% unlist()


# ---------------------------------------------------------------------------
# 2. eGC clones also seen in blood (all compartments), collapsed + down-sampled
# ---------------------------------------------------------------------------
tyche_clones <- pooled_clones %>%
  mutate(
    cell_type = case_when(
      tissue_sample %in% bulk_thymus_samples ~ "?",
      tissue_sample %in% blood_month0_samples ~ "other",
      tissue_sample %in% blood_month12_samples ~ "other",
      tissue_sample %in% spatial_thymus_samples & !is.na(polygon_id) ~ "GC",
      tissue_sample %in% spatial_thymus_samples & is.na(polygon_id) ~ "other",
      TRUE ~ NA_character_
    ),
    tissue = case_when(
      tissue_sample %in% bulk_thymus_samples ~ "bulk_thymus",
      tissue_sample %in% blood_month0_samples ~ "blood_month0",
      tissue_sample %in% blood_month12_samples ~ "blood_month12",
      tissue_sample %in% spatial_thymus_samples ~ "spatial_thymus",
      TRUE ~ NA_character_
    )
  )

gc_clones <- tyche_clones %>%
  group_by(clone_id) %>%
  summarize(n_gcb = sum(cell_type == "GC"),
            n_blood_0 = sum(tissue == "blood_month0"),
            n_blood_12 = sum(tissue == "blood_month12"), .groups = "drop") %>%
  filter(n_gcb > 0, n_blood_0 > 0 | n_blood_12 > 0) %>%
  arrange(desc(n_gcb))
message("eGC clones also in blood (m0 or m12): ", nrow(gc_clones))

tyche_clones <- tyche_clones %>% filter(clone_id %in% gc_clones$clone_id)
tyche_clones$polygon_id <- ifelse(is.na(tyche_clones$polygon_id), "other", tyche_clones$polygon_id)

tyche_f_clones_collapsed <- formatClones(
  tyche_clones,
  id = "tissue_seq_id",
  traits = c("tissue", "cell_type", "clone_id", "polygon_id"),
  collapse = TRUE
)

# Large clones are down-sampled so no single clone dominates the TyCHE run.
set.seed(20260805)
tyche_f_clones_collapsed <- sampleClones(tyche_f_clones_collapsed, size = 100, group = c("cell_type", "tissue", "polygon_id"))
saveRDS(tyche_f_clones_collapsed, file = file.path(output_dir, "tyche_f_clones_spatial_bulk_ds.rds"))
message("wrote tyche_f_clones_spatial_bulk_ds.rds (", nrow(tyche_f_clones_collapsed), " clones)")
cat("DONE_TYCHE\n")

clones <- tyche_f_clones_collapsed$clone_id
gc_props <- lapply(tyche_f_clones_collapsed$data, function(dat){
  sum(dat@data$cell_type == "GC") / nrow(dat@data)
}) %>% unlist()
g <- ggplot(data.frame(clone = clones, gc_prop = gc_props), aes(x = clone, y = gc_prop)) + geom_col()
ggsave("fig_5_mg/07_tyche/analysis/gc_props.png", plot = g)

# Save bulk only clones as tsv
bulk_clones <- pooled_clones %>%
  mutate(
    cell_type = case_when(
      tissue_sample %in% bulk_thymus_samples ~ "GC",
      tissue_sample %in% blood_month0_samples ~ "other",
      tissue_sample %in% blood_month12_samples ~ "other",
      tissue_sample %in% spatial_thymus_samples & !is.na(polygon_id) ~ "GC",
      tissue_sample %in% spatial_thymus_samples & is.na(polygon_id) ~ "other",
      TRUE ~ NA_character_
    ),
    tissue = case_when(
      tissue_sample %in% bulk_thymus_samples ~ "bulk_thymus",
      tissue_sample %in% blood_month0_samples ~ "blood_month0",
      tissue_sample %in% blood_month12_samples ~ "blood_month12",
      tissue_sample %in% spatial_thymus_samples ~ "spatial_thymus",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(tissue %in% c("bulk_thymus", "blood_month0", "blood_month12"))
airr::write_rearrangement(bulk_clones, file = file.path(output_dir, "bulk_clones.tsv"))
