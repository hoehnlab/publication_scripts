#!/usr/bin/env Rscript

# Per-GC BCR abundance / diversity / dominance metrics on the two multi-sample
# objects.
#
# The per-polygon work runs THROUGH the SIRUP object:
#   * n_bcr_positive_barcodes / n_bcr_sequences / n_clones  -> polygonReceptorSummary()
#   * effective_shannon / inverse_simpson                   -> polygonDiversity() + summarizePolygonDiversity()
#   * n_distinct_bcrs + assignment-based dominance metrics   -> withPolygons() (SIRUP polygon split),
#     computing the dominance formulas inside the per-polygon callback.
# The only remaining hand-rolled dplyr is the per-SECTION non-singleton clone
# flag (`ns`), which SIRUP cannot express as a polygon summary (see OUTSIDE-OBJECT
# note below), and the GC spot count read from the SIRUP-annotated Seurat metadata.
#
# Multisample notes: getSpatial() returns a LIST, so GC spot counts bind each
# section's annotated Seurat metadata (polygon_id is globally unique + section
# tagged, so counts never collapse across sections). The `ns` flag is scoped PER
# SECTION using the receptor `sample` field.

suppressPackageStartupMessages({
  library(alakazam)
  library(data.table)
  library(dplyr)
  library(tibble)
})

paths_file <- Sys.getenv("MS_FIG3_PATHS",
  file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R"))
if (!file.exists(paths_file)) paths_file <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R")
source(paths_file)
if (identical(Sys.getenv("SIRUP_INSTALLED", ""), "1")) library(SIRUP) else devtools::load_all(sirup_path, quiet = TRUE)
set.seed(74727L)  # reproducibility seed (SIRUP)

# Per-polygon assignment metrics, run through withPolygons() so the SIRUP polygon
# table defines the groups. `dat` is one polygon's receptor rows (all loci).
assignment_metrics_fun <- function(dat) {
  dat <- dat[!is.na(dat$clone_id) & dat$clone_id != "", , drop = FALSE]
  if (nrow(dat) == 0L) {
    return(tibble(
      n_distinct_bcrs = 0L,
      n_bcr_clone_assignments = 0L,
      n_clones_excluding_singletons = 0L,
      simpson = NA_real_,
      top_clone_fraction = NA_real_,
      singleton_clone_fraction = NA_real_
    ))
  }
  n_distinct_bcrs <- dplyr::n_distinct(dat$sequence_id)
  clone_barcode_counts <- dat %>%
    distinct(barcode_10x, clone_id, ns) %>%
    count(clone_id, ns, name = "n_barcodes")
  nb <- clone_barcode_counts$n_barcodes
  tibble(
    n_distinct_bcrs = as.integer(n_distinct_bcrs),
    n_bcr_clone_assignments = sum(nb),
    n_clones_excluding_singletons = sum(clone_barcode_counts$ns),
    simpson = 1 - sum((nb / sum(nb))^2),
    top_clone_fraction = max(nb) / sum(nb),
    singleton_clone_fraction = sum(nb == 1) / length(nb)
  )
}

run_one <- function(obj_rds, tissue) {
  message("\n=== gc metrics: ", tissue, " ===")
  sirup <- readSIRUP(file.path(dominance_dir, obj_rds))

  # --- In-object polygon summaries --------------------------------------------
  sirup <- polygonReceptorSummary(sirup, polygon_id = "polygon_id", clone = "clone_id",
                                  spatial_id = "barcode_10x", include_total_spots = TRUE,
                                  analysis_name = "gc_polygon_receptor_summary", slot = "bcr")
  # common_size = FALSE: analyse each GC alone, as in the analysis of the paper. (SIRUP resamples
  # all polygons to one size by default.)
  sirup <- polygonDiversity(sirup, polygon_id = "polygon_id", clone = "clone_id", common_size = FALSE,
                            min_n = 1, min_q = 0, max_q = 2, step_q = 1, analysis_name = "gc_polygon_diversity", slot = "bcr")
  sirup <- summarizePolygonDiversity(sirup, slot = "bcr", q = 1, diversity_analysis = "gc_polygon_diversity", analysis_name = "gc_effective_shannon")
  sirup <- summarizePolygonDiversity(sirup, slot = "bcr", q = 2, diversity_analysis = "gc_polygon_diversity", analysis_name = "gc_inverse_simpson")

  receptor_summary <- getAnalysis(sirup, "gc_polygon_receptor_summary") %>%
    transmute(polygon_id = as.character(polygon_id), n_bcr_positive_barcodes = n_spatial_ids,
              n_bcr_sequences = n_receptors, n_clones = n_clones)
  eff <- getAnalysis(sirup, "gc_effective_shannon") %>% transmute(polygon_id = as.character(polygon_id), effective_shannon = d)
  isi <- getAnalysis(sirup, "gc_inverse_simpson") %>% transmute(polygon_id = as.character(polygon_id), inverse_simpson = d)

  # --- GC spot counts + polygon->section map, fully in-object ---
  # n_region_barcodes = ALL spots inside each GC (not just BCR-bearing), from
  # polygonReceptorSummary(include_total_spots = TRUE) -> n_total_spatial_ids. The
  # polygon->section (`dataset`) map comes from
  # each stored polygon's own `sample`/`spatial_sample` tag (one section per polygon).
  region_barcode_counts <- getAnalysis(sirup, "gc_polygon_receptor_summary") %>%
    transmute(polygon_id = as.character(polygon_id), n_region_barcodes = n_total_spatial_ids)
  poly_tbl <- getPolygons(sirup)
  poly_dataset <- tibble::tibble(
    polygon_id = as.character(poly_tbl$polygon_id),
    dataset = vapply(poly_tbl$vertices, function(v) {
      scol <- intersect(c("sample", "spatial_sample"), names(v))
      s <- if (length(scol)) unique(as.character(v[[scol[[1L]]]])) else character(0)
      s <- s[!is.na(s) & nzchar(s)]
      if (length(s)) s[[1L]] else NA_character_
    }, character(1))
  )

  # --- Per-section non-singleton clone flag (joined onto receptors) ------------
  receptor_df <- getReceptors(sirup, slot = "bcr") %>% as.data.frame() %>%
    mutate(polygon_id = as.character(polygon_id), clone_id = as.character(clone_id),
           barcode_10x = as.character(barcode_10x), sequence_id = as.character(sequence_id),
           sample = as.character(sample))
  # OUTSIDE-OBJECT: "non-singleton" is a clone with >1 sequence WITHIN its
  # section. SIRUP has no per-sample clone-size summary, so compute it on the
  # receptor table using the `sample` field, then attach as a column.
  section_clone_n <- receptor_df %>% filter(!is.na(clone_id), clone_id != "") %>%
    count(sample, clone_id, name = "section_clone_n")
  non_singleton <- section_clone_n %>% filter(section_clone_n > 1) %>% transmute(sample, clone_id, ns = TRUE)
  receptor_df <- receptor_df %>%
    left_join(non_singleton, by = c("sample", "clone_id")) %>%
    mutate(ns = coalesce(ns, FALSE))

  # --- Assignment metrics via the SIRUP polygon split -------------------------
  am_list <- withPolygons(receptor_df, assignment_metrics_fun,
                          polygons = getPolygons(sirup), polygon_id = "polygon_id", slot = "bcr")
  assignment_metrics <- bind_rows(am_list, .id = "polygon_id")

  metrics <- tibble(polygon_id = as.character(getPolygons(sirup)$polygon_id)) %>%
    left_join(poly_dataset, by = "polygon_id") %>%
    left_join(region_barcode_counts, by = "polygon_id") %>%
    left_join(receptor_summary, by = "polygon_id") %>%
    left_join(assignment_metrics, by = "polygon_id") %>%
    left_join(eff, by = "polygon_id") %>% left_join(isi, by = "polygon_id") %>%
    mutate(n_region_barcodes = coalesce(n_region_barcodes, 0L),
           n_distinct_bcrs = coalesce(n_distinct_bcrs, 0L),
           n_bcr_clone_assignments = coalesce(n_bcr_clone_assignments, 0L),
           n_clones_excluding_singletons = coalesce(n_clones_excluding_singletons, 0L),
           shannon = if_else(is.na(effective_shannon), NA_real_, log(effective_shannon)),
           tissue = tissue,
           sample_label = bcr_sample_label(dataset),
           bcr_detection_rate = n_bcr_positive_barcodes / n_region_barcodes,
           distinct_bcrs_per_region_barcode = n_distinct_bcrs / n_region_barcodes,
           distinct_bcrs_per_100_region_barcodes = 100 * distinct_bcrs_per_region_barcode,
           bcr_positive_barcodes_per_100_region_barcodes = 100 * bcr_detection_rate,
           bcr_sequences_per_100_region_barcodes = 100 * n_bcr_sequences / n_region_barcodes) %>%
    select(polygon_id, n_region_barcodes, n_distinct_bcrs, n_bcr_positive_barcodes, n_bcr_sequences,
           n_bcr_clone_assignments, n_clones, n_clones_excluding_singletons, shannon, effective_shannon,
           simpson, inverse_simpson, top_clone_fraction, singleton_clone_fraction, tissue, sample_label,
           dataset, bcr_detection_rate, distinct_bcrs_per_region_barcode,
           distinct_bcrs_per_100_region_barcodes, bcr_positive_barcodes_per_100_region_barcodes,
           bcr_sequences_per_100_region_barcodes)

  # Store the GC metric table on the object and keep a per-tissue copy.
  sirup <- setAnalysis(sirup, "gc_metrics", metrics)
  saveSIRUP(sirup, file.path(gc_metrics_dir, paste0(tissue, "_sirup_gc_metrics.rds")))
  fwrite(metrics, file.path(gc_metrics_dir, paste0(tissue, "_gc_metrics.csv")))
  message("  GCs: ", nrow(metrics), " | with BCR: ", sum(metrics$n_bcr_sequences > 0, na.rm = TRUE))
  metrics
}

thy <- run_one("thymus_sirup_dominance.rds", "Thymus")
ton <- run_one("tonsil_sirup_dominance.rds", "Tonsil")
gc_summary <- bind_rows(thy, ton)
fwrite(gc_summary, file.path(gc_metrics_dir, "bcr_abundance_diversity_dominance_per_gc.csv"))

sample_summary <- gc_summary %>%
  group_by(tissue, sample_label, dataset) %>%
  summarise(
    n_gcs = n(),
    n_gcs_with_bcr = sum(n_bcr_sequences > 0),
    n_region_barcodes_total = sum(n_region_barcodes),
    n_distinct_bcrs_total = sum(n_distinct_bcrs),
    n_bcr_positive_barcodes_total = sum(n_bcr_positive_barcodes),
    n_bcr_sequences_total = sum(n_bcr_sequences),
    median_n_distinct_bcrs = median(n_distinct_bcrs, na.rm = TRUE),
    median_distinct_bcrs_per_100_region_barcodes = median(distinct_bcrs_per_100_region_barcodes, na.rm = TRUE),
    median_bcr_detection_rate = median(bcr_detection_rate, na.rm = TRUE),
    median_n_clones = median(n_clones, na.rm = TRUE),
    median_n_clones_excluding_singletons = median(n_clones_excluding_singletons, na.rm = TRUE),
    median_effective_shannon = median(effective_shannon, na.rm = TRUE),
    median_top_clone_fraction = median(top_clone_fraction, na.rm = TRUE),
    .groups = "drop"
  )
fwrite(sample_summary, file.path(gc_metrics_dir, "bcr_abundance_diversity_dominance_per_sample.csv"))

message("\nTotal GCs: ", nrow(gc_summary))
