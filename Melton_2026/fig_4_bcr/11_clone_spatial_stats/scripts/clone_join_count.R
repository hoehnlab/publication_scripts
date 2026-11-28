#!/usr/bin/env Rscript

# Spatial autocorrelation of clone membership (panel g) via the join-count test.
# For each expanded clone (>= 2
# sequences in its section) we ask whether the clone's spots are more spatially
# clustered than expected. Two variants:
#   (i)  "all"     -- all clones with >= 1 GC-resident sequence, tested over all
#                     BCR-positive spots in the section (tissue-wide).
#   (ii) "gc_only" -- restrict the spot set to GC-resident spots only, pooled
#                     across GCs within the section.
# The per-clone statistic written out is the standardized join-count z.
#
# MULTISAMPLE: we pass the SIRUP OBJECT with use_stored_polygons = FALSE, so
# spatialCloneJoinCount builds ONE TISSUE-WIDE neighbor graph PER SECTION (routed
# by the composite (sample, spatial_id) key). Without use_stored_polygons = FALSE,
# the object's stored GC polygons would switch it to a tiny graph per GC.
# (join-count is a per-spot binary autocorrelation; multiple sequences at one spot
# collapse to one spot node.) The section of each row comes from its `image`.

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
})

paths_file <- Sys.getenv("MS_FIG3_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R"))
if (!file.exists(paths_file)) paths_file <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R")
source(paths_file)
if (identical(Sys.getenv("SIRUP_INSTALLED", ""), "1")) library(SIRUP) else devtools::load_all(sirup_path, quiet = TRUE)
set.seed(74727L)  # reproducibility seed (SIRUP)

output_dir <- clone_stats_dir
spatial_id_col <- "barcode_10x"
min_seqs <- 2L  # "expanded" clone definition

# Recover the section of each summary row from its "<sample>::<image>" label.
image_to_sample <- function(image) {
  s <- sirupSampleFromImage(image)
  ifelse(is.na(s), as.character(image), s)
}

# Run one join-count variant on a tissue OBJECT (tissue-wide graph per section via
# use_stored_polygons = FALSE); tag rows with sample/tissue/variant. NULL if nothing.
run_variant <- function(object, receptors, clone_ids, tissue_name, variant) {
  if (length(clone_ids) == 0L) return(NULL)
  res <- tryCatch(
    spatialCloneJoinCount(
      object = object,
      slot = "bcr",
      receptors = receptors,
      spatial_id = spatial_id_col,
      clone = "clone_id",
      clone_val = clone_ids,
      polygon = NULL,
      use_stored_polygons = FALSE,   # tissue-wide graph per section, not per GC
      min_spatial_ids = 2,
      image_scale = image_scale,
      swap_coords = swap_coords,
      alternative = "greater"
    ),
    error = function(e) {
      message("  ", variant, ": ", conditionMessage(e))
      NULL
    }
  )
  if (is.null(res) || nrow(res$summary) == 0L) return(NULL)
  res$summary %>%
    mutate(sample = image_to_sample(image), tissue = tissue_name, variant = variant) %>%
    as_tibble()
}

objects <- list(
  thymus = list(rds = thymus_object_rds, tissue = "thymus"),
  tonsil = list(rds = tonsil_object_rds, tissue = "tonsil")
)

results <- list()
for (nm in names(objects)) {
  tissue_name <- objects[[nm]]$tissue
  message("Join count object: ", nm)
  sirup_object <- readSIRUP(objects[[nm]]$rds)
  receptors <- getReceptors(sirup_object, slot = "bcr")
  if (!all(c(spatial_id_col, "clone_id", "polygon_id") %in% names(receptors))) next
  receptors <- receptors %>% filter(!is.na(clone_id), nzchar(as.character(clone_id)))

  # Expanded clones (>= 2 sequences in a section) that touch a GC at all.
  expanded <- receptors %>% count(sample, clone_id, name = "n_seq") %>%
    filter(n_seq >= min_seqs) %>% pull(clone_id) %>% as.character() %>% unique()
  clones_with_gc <- receptors %>% filter(!is.na(polygon_id)) %>%
    distinct(clone_id) %>% pull(clone_id) %>% as.character()
  clones_all <- intersect(expanded, clones_with_gc)

  # GC-only variant: GC-resident spot set; clones with >= 2 GC-resident seqs/section.
  receptors_gc <- receptors %>% filter(!is.na(polygon_id))
  expanded_gc <- receptors_gc %>% count(sample, clone_id, name = "n_seq") %>%
    filter(n_seq >= min_seqs) %>% pull(clone_id) %>% as.character() %>% unique()

  obj_rows <- bind_rows(
    run_variant(sirup_object, receptors, clones_all, tissue_name, "all"),
    run_variant(sirup_object, receptors_gc, expanded_gc, tissue_name, "gc_only")
  )
  if (!is.null(obj_rows) && nrow(obj_rows) > 0L) {
    sirup_object <- setAnalysis(sirup_object, "clone_join_count", obj_rows)
    saveSIRUP(sirup_object, file.path(output_dir, paste0(nm, "_sirup_join_count.rds")))
    results[[nm]] <- obj_rows
  }
}

join_count <- bind_rows(Filter(Negate(is.null), results))
if (nrow(join_count) == 0L) {
  stop("No clones could be tested for spatial autocorrelation in any sample.")
}

# One row per (sample, clone, variant): keep the most clustered group.
join_count_per_clone <- join_count %>%
  group_by(tissue, sample, variant, clone_id) %>%
  summarise(
    statistic = max(statistic, na.rm = TRUE),
    p_value = min(p_value, na.rm = TRUE),
    observed_join_count = max(observed_join_count, na.rm = TRUE),
    n_clone_spatial_ids = max(n_clone_spatial_ids, na.rm = TRUE),
    n_spatial_ids = max(n_spatial_ids, na.rm = TRUE),
    .groups = "drop"
  )

write_tsv(join_count, file.path(output_dir, "clone_join_count_all_groups.tsv"))
write_tsv(join_count_per_clone, file.path(output_dir, "clone_join_count.tsv"))
message("Wrote join-count autocorrelation for ", nrow(join_count_per_clone), " (sample, clone, variant) rows to ", output_dir)
