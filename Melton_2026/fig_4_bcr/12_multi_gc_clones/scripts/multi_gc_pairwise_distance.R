#!/usr/bin/env Rscript

# For multi-GC clones (panel k): the pairwise physical distance between the GCs a
# clone spans, in normalized Euclidean space (native distance / section diagonal).
# MULTI-SAMPLE, SIRUP-native.
#
# Uses the package's section-aware helpers:
#   * polygonPairwiseDistance(object) returns, for every WITHIN-SECTION polygon
#     pair, the centroid-to-centroid distance and the distance normalized by that
#     section's own diagonal (via polygonCentroids + spatialCoordinateExtents).
#     It never pairs polygons from different sections, so cross-slice distances
#     cannot be formed.
# We then keep only the GC pairs that a multi-GC clone actually spans.
#
# MULTISAMPLE SPATIAL-CRITICAL: multi-GC clones are detected per (sample, clone_id)
# -- a clone's GC set is the distinct polygon_ids it occupies WITHIN one section,
# so a clone in two sections is two independent units and its GCs never mix across
# sections. Pair distances are looked up from polygonPairwiseDistance, which is
# itself per-section, so the section guard is inherited.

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
min_seqs <- 2L
pair_key <- function(sample, a, b) paste(sample, pmin(a, b), pmax(a, b), sep = "\r")

objects <- list(
  thymus = list(rds = thymus_object_rds, tissue = "thymus"),
  tonsil = list(rds = tonsil_object_rds, tissue = "tonsil")
)

pair_rows <- list()
for (nm in names(objects)) {
  tissue_name <- objects[[nm]]$tissue
  message("Multi-GC distances object: ", nm)

  sirup_object <- readSIRUP(objects[[nm]]$rds)
  receptors <- getReceptors(sirup_object, slot = "bcr")
  if (!all(c("sample", "clone_id", "polygon_id") %in% names(receptors)) || nrow(getPolygons(sirup_object)) == 0L) next

  # All within-section GC-centroid pairwise distances, normalized by each section's
  # own diagonal. polygonPairwiseDistance = polygonCentroids + spatialCoordinateExtents
  # internally; both are sample-aware, so every pair is intra-section.
  pw <- polygonPairwiseDistance(sirup_object, normalize_by_diagonal = TRUE,
                                image_scale = image_scale, swap_coords = swap_coords)
  if (nrow(pw) == 0L) next
  pw <- pw %>% mutate(.key = pair_key(as.character(sample),
                                      as.character(polygon_id_1), as.character(polygon_id_2)))
  dist_native <- setNames(pw$distance, pw$.key)
  dist_norm <- setNames(pw$normalized_distance, pw$.key)

  # Multi-GC expanded clones PER SECTION: GCs each (sample, clone) occupies,
  # "expanded" = >= 2 sequences within the section.
  clone_gcs <- receptors %>%
    filter(!is.na(clone_id), nzchar(as.character(clone_id))) %>%
    group_by(sample, clone_id) %>%
    filter(n() >= min_seqs) %>%
    ungroup() %>%
    filter(!is.na(polygon_id)) %>%
    distinct(sample, clone_id, polygon_id) %>%
    mutate(polygon_id = as.character(polygon_id))

  multi_clones <- clone_gcs %>% count(sample, clone_id, name = "n_gcs") %>% filter(n_gcs >= 2)
  if (nrow(multi_clones) == 0L) next

  obj_pair_rows <- list()
  for (i in seq_len(nrow(multi_clones))) {
    smp <- multi_clones$sample[[i]]
    cid <- multi_clones$clone_id[[i]]
    gc_ids <- clone_gcs$polygon_id[clone_gcs$sample == smp & clone_gcs$clone_id == cid]
    if (length(gc_ids) < 2L) next
    combos <- utils::combn(gc_ids, 2L)
    keys <- pair_key(smp, combos[1, ], combos[2, ])
    obj_pair_rows[[length(obj_pair_rows) + 1L]] <- tibble(
      tissue = tissue_name, sample = smp, clone_id = as.character(cid),
      n_gcs = length(gc_ids),
      gc_a = combos[1, ], gc_b = combos[2, ],
      dist_native = unname(dist_native[keys]),
      dist_normalized = unname(dist_norm[keys])
    )
  }

  obj_pairwise <- bind_rows(obj_pair_rows)
  if (nrow(obj_pairwise) > 0L) {
    sirup_object <- setAnalysis(sirup_object, "multi_gc_pairwise_distances", obj_pairwise)
    saveSIRUP(sirup_object, file.path(output_dir, paste0(nm, "_sirup_multi_gc.rds")))
    pair_rows[[nm]] <- obj_pairwise
  }
}

pairwise <- bind_rows(pair_rows)
if (nrow(pairwise) == 0L) {
  stop("No multi-GC clones with >= 2 distinct GCs were found in any sample.")
}
write_tsv(pairwise, file.path(output_dir, "multi_gc_pairwise_distances.tsv"))
message("Wrote ", nrow(pairwise), " GC-pair distances across ",
        dplyr::n_distinct(paste(pairwise$sample, pairwise$clone_id)), " multi-GC clones to ", output_dir)
