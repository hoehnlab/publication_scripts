#!/usr/bin/env Rscript

# Estimate selection pressure for thymus and tonsil clones using shazam's BASELINe
# (main Fig. 3e).
#
# In-object sourcing: the per-clone receptor table is read from the two
# multi-sample SHM objects (step 05) via getReceptors().
# Thymus = both slices pooled; tonsil = all six sections pooled.
# Every clone_id is globally unique within its tissue object, so the whole-tissue
# consensus unit (clone_id) needs no further sample namespacing.

suppressPackageStartupMessages({
  library(alakazam)
  library(dplyr)
  library(dowser)
  library(ggplot2)
  library(readr)
  library(shazam)
  library(stringr)
  library(tibble)
})

paths_file <- Sys.getenv("MS_FIG3_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R"))
if (!file.exists(paths_file)) paths_file <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R")
source(paths_file)
if (identical(Sys.getenv("SIRUP_INSTALLED", ""), "1")) library(SIRUP) else devtools::load_all(sirup_path, quiet = TRUE)
set.seed(74727L)  # reproducibility seed (SIRUP)

output_dir <- baseline_dir
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

germline_refs <- readIMGT(imgt_path)

# ---- In-object receptor source: combined AIRR (with mu_freq from step 05) ----
thymus_obj <- readSIRUP(file.path(shm_dir, "thymus_sirup_shm.rds"))
tonsil_obj <- readSIRUP(file.path(shm_dir, "tonsil_sirup_shm.rds"))

tonsil_db <- getReceptors(tonsil_obj, slot = "bcr") %>%
  as.data.frame() %>%
  mutate(tissue = "tonsil")
thymus_db <- getReceptors(thymus_obj, slot = "bcr") %>%
  as.data.frame() %>%
  mutate(tissue = "thymus")

# Keep every sequence of any clone that has >=1 sequence inside a GC polygon
# (a clone-level GC filter, NOT a sequence-level one). The per-clone consensus is
# then built from ALL of that clone's sequences. (Multi-sample: polygon_id is a
# globally-unique, section-tagged id, so a blank/NA value means "not in a GC".)
tonsil_gc_clones <- tonsil_db %>%
  filter(!is.na(polygon_id), polygon_id != "") %>%
  pull(clone_id) %>%
  unique()
thymus_gc_clones <- thymus_db %>%
  filter(!is.na(polygon_id), polygon_id != "") %>%
  pull(clone_id) %>%
  unique()
tonsil_db <- tonsil_db %>%
  filter(clone_id %in% tonsil_gc_clones)
thymus_db <- thymus_db %>%
  filter(clone_id %in% thymus_gc_clones)

message(
  "Restricted BASELINe input to clones with >=1 GC sequence (all their sequences kept): tonsil ",
  nrow(tonsil_db), "; thymus ", nrow(thymus_db)
)

tonsil_db <- createGermlines(
  tonsil_db,
  germline_refs,
  id = "tissue_seq_id",
  clone = "clone_id",
  nproc = 8
)

thymus_db <- createGermlines(
  thymus_db,
  germline_refs,
  id = "tissue_seq_id",
  clone = "clone_id",
  nproc = 8
)

write_tsv(
  tonsil_db,
  file.path(output_dir, "clones_tonsil_all_sections_igh_with_shm_germlines.tsv")
)
write_tsv(
  thymus_db,
  file.path(output_dir, "clones_thymus_spatial_only_igh_with_shm_germlines.tsv")
)
saveRDS(
  tonsil_db,
  file.path(output_dir, "clones_tonsil_all_sections_igh_with_shm_germlines.rds")
)
saveRDS(
  thymus_db,
  file.path(output_dir, "clones_thymus_spatial_only_igh_with_shm_germlines.rds")
)

tonsil_consensus <- collapseClones(
  tonsil_db,
  cloneColumn = "clone_id",
  sequenceColumn = "sequence_alignment",
  germlineColumn = "germline_alignment_d_mask",
  muFreqColumn = "mu_freq",
  regionDefinition = IMGT_V,
  method = "thresholdedFreq",
  minimumFrequency = 0.6,
  includeAmbiguous = FALSE,
  breakTiesStochastic = FALSE,
  nproc = 8,
  fields = c("tissue")
) %>%
  mutate(
    tissue = "tonsil",
    baseline_group = "tonsil"
  )

thymus_consensus <- collapseClones(
  thymus_db,
  cloneColumn = "clone_id",
  sequenceColumn = "sequence_alignment",
  germlineColumn = "germline_alignment_d_mask",
  muFreqColumn = "mu_freq",
  regionDefinition = IMGT_V,
  method = "thresholdedFreq",
  minimumFrequency = 0.6,
  includeAmbiguous = FALSE,
  breakTiesStochastic = FALSE,
  nproc = 8,
  fields = c("tissue")
) %>%
  mutate(
    tissue = "thymus",
    baseline_group = "thymus"
  )

consensus_db <- bind_rows(thymus_consensus, tonsil_consensus) %>%
  filter(
    !is.na(clonal_sequence),
    !is.na(clonal_germline),
    !is.na(junction_length)
  )

consensus_mutations <- observedMutations(
  consensus_db,
  sequenceColumn = "clonal_sequence",
  germlineColumn = "clonal_germline",
  regionDefinition = NULL,
  frequency = TRUE,
  combine = TRUE,
  nproc = 8
)

consensus_db <- consensus_db %>%
  mutate(consensus_mu_freq = consensus_mutations$mu_freq)

write_tsv(
  consensus_db,
  file.path(output_dir, "baseline_clonal_consensus_input.tsv")
)
saveRDS(
  consensus_db,
  file.path(output_dir, "baseline_clonal_consensus_input.rds")
)

baseline_tissue <- calcBaseline(
  consensus_db,
  sequenceColumn = "clonal_sequence",
  germlineColumn = "clonal_germline",
  regionDefinition = IMGT_V,
  testStatistic = "focused",
  juncLengthColumn = "junction_length",
  nproc = 8
)

baseline_tissue_grouped <- groupBaseline(
  baseline_tissue,
  groupBy = "baseline_group",
  nproc = 8
)
baseline_tissue_tests <- testBaseline(
  baseline_tissue_grouped,
  groupBy = "baseline_group"
)

saveRDS(
  baseline_tissue,
  file.path(output_dir, "baseline_by_clone_tissue.rds")
)
saveRDS(
  baseline_tissue_grouped,
  file.path(output_dir, "baseline_grouped_tissue.rds")
)
write_tsv(
  as_tibble(baseline_tissue_tests),
  file.path(output_dir, "baseline_tissue_tests.tsv")
)

# Per-tissue sigma point estimates + CIs, so the figure can draw the sigma
# dotplot (panel c) as a pure replot instead of recomputing shazam.
baseline_tissue_sigma <- summarizeBaseline(baseline_tissue_grouped, returnType = "df")
write_tsv(
  as_tibble(baseline_tissue_sigma),
  file.path(output_dir, "baseline_sigma_tissue.tsv")
)

pdf(file.path(output_dir, "baseline_density_tissue.pdf"), width = 7, height = 5)
print(
  plotBaselineDensity(
    baseline_tissue_grouped,
    idColumn = "baseline_group",
    groupColumn = "baseline_group",
    colorElement = "id",
    title = "BASELINe selection pressure by tissue",
    sigmaLimits = c(-3, 3),
    silent = TRUE
  )
)
dev.off()

png(
  file.path(output_dir, "baseline_density_tissue.png"),
  width = 1800,
  height = 1300,
  res = 220
)
print(
  plotBaselineDensity(
    baseline_tissue_grouped,
    idColumn = "baseline_group",
    groupColumn = "baseline_group",
    colorElement = "id",
    title = "BASELINe selection pressure by tissue",
    sigmaLimits = c(-3, 3),
    silent = TRUE
  )
)
dev.off()

# Restrict both tissues to their shared clonal-consensus SHM range. This keeps
# all clones whose consensus SHM values are comparable without imposing a
# one-to-one matching scheme.
shared_shm_min <- max(
  min(consensus_db$consensus_mu_freq[consensus_db$tissue == "thymus"], na.rm = TRUE),
  min(consensus_db$consensus_mu_freq[consensus_db$tissue == "tonsil"], na.rm = TRUE)
)
shared_shm_max <- min(
  max(consensus_db$consensus_mu_freq[consensus_db$tissue == "thymus"], na.rm = TRUE),
  max(consensus_db$consensus_mu_freq[consensus_db$tissue == "tonsil"], na.rm = TRUE)
)

consensus_common_shm <- consensus_db %>%
  filter(
    !is.na(consensus_mu_freq),
    consensus_mu_freq >= shared_shm_min,
    consensus_mu_freq <= shared_shm_max
  ) %>%
  mutate(baseline_group = paste0(tissue, "_common_shm_range"))

baseline_common_shm <- calcBaseline(
  consensus_common_shm,
  sequenceColumn = "clonal_sequence",
  germlineColumn = "clonal_germline",
  regionDefinition = IMGT_V,
  testStatistic = "focused",
  juncLengthColumn = "junction_length",
  nproc = 8
)

baseline_common_shm_grouped <- groupBaseline(
  baseline_common_shm,
  groupBy = "baseline_group",
  nproc = 8
)
baseline_common_shm_tests <- testBaseline(
  baseline_common_shm_grouped,
  groupBy = "baseline_group"
)

write_tsv(
  consensus_common_shm,
  file.path(output_dir, "baseline_clonal_consensus_common_shm_range.tsv")
)
saveRDS(
  baseline_common_shm,
  file.path(output_dir, "baseline_by_clone_common_shm_range.rds")
)
saveRDS(
  baseline_common_shm_grouped,
  file.path(output_dir, "baseline_grouped_common_shm_range.rds")
)
write_tsv(
  as_tibble(baseline_common_shm_tests),
  file.path(output_dir, "baseline_common_shm_range_tests.tsv")
)

pdf(
  file.path(output_dir, "baseline_density_common_shm_range.pdf"),
  width = 7,
  height = 5
)
print(
  plotBaselineDensity(
    baseline_common_shm_grouped,
    idColumn = "baseline_group",
    groupColumn = "baseline_group",
    colorElement = "id",
    title = "BASELINe selection pressure in shared SHM range",
    sigmaLimits = c(-3, 3),
    silent = TRUE
  )
)
dev.off()

png(
  file.path(output_dir, "baseline_density_common_shm_range.png"),
  width = 1800,
  height = 1300,
  res = 220
)
print(
  plotBaselineDensity(
    baseline_common_shm_grouped,
    idColumn = "baseline_group",
    groupColumn = "baseline_group",
    colorElement = "id",
    title = "BASELINe selection pressure in shared SHM range",
    sigmaLimits = c(-3, 3),
    silent = TRUE
  )
)
dev.off()

# Make a simple one-to-one nearest-neighbor SHM pairing between tissues. Each
# paired thymus clone is assigned to the closest unused tonsil clone by
# clonal-consensus SHM. Tonsil has fewer clones, so not every thymus clone can be
# retained without reusing tonsil clones. Clones are used at most once, and pairs
# are filtered to a small absolute SHM difference so the comparison is not
# dominated by very distant matches.
thymus_for_pairing <- consensus_db %>%
  filter(tissue == "thymus", !is.na(consensus_mu_freq)) %>%
  arrange(consensus_mu_freq) %>%
  mutate(thymus_pair_id = row_number())
tonsil_for_pairing <- consensus_db %>%
  filter(tissue == "tonsil", !is.na(consensus_mu_freq)) %>%
  arrange(consensus_mu_freq) %>%
  mutate(tonsil_pair_id = row_number())

pair_rows <- list()
pair_index <- 1L

shared_exact_mu <- intersect(
  unique(thymus_for_pairing$consensus_mu_freq),
  unique(tonsil_for_pairing$consensus_mu_freq)
)

used_thymus_pair_ids <- integer()
used_tonsil_pair_ids <- integer()

for (mu in shared_exact_mu) {
  thymus_rows <- thymus_for_pairing %>%
    filter(consensus_mu_freq == mu, !thymus_pair_id %in% used_thymus_pair_ids)
  tonsil_rows <- tonsil_for_pairing %>%
    filter(consensus_mu_freq == mu, !tonsil_pair_id %in% used_tonsil_pair_ids)
  n_pairs <- min(nrow(thymus_rows), nrow(tonsil_rows))

  if (n_pairs > 0) {
    pair_rows[[pair_index]] <- tibble(
      thymus_pair_id = thymus_rows$thymus_pair_id[seq_len(n_pairs)],
      thymus_clone_id = thymus_rows$clone_id[seq_len(n_pairs)],
      thymus_mu_freq = thymus_rows$consensus_mu_freq[seq_len(n_pairs)],
      tonsil_pair_id = tonsil_rows$tonsil_pair_id[seq_len(n_pairs)],
      tonsil_clone_id = tonsil_rows$clone_id[seq_len(n_pairs)],
      tonsil_mu_freq = tonsil_rows$consensus_mu_freq[seq_len(n_pairs)],
      match_method = "exact"
    )
    used_thymus_pair_ids <- c(used_thymus_pair_ids, thymus_rows$thymus_pair_id[seq_len(n_pairs)])
    used_tonsil_pair_ids <- c(used_tonsil_pair_ids, tonsil_rows$tonsil_pair_id[seq_len(n_pairs)])
    pair_index <- pair_index + 1L
  }
}

remaining_thymus <- thymus_for_pairing %>%
  filter(!thymus_pair_id %in% used_thymus_pair_ids) %>%
  arrange(consensus_mu_freq)
remaining_tonsil <- tonsil_for_pairing %>%
  filter(!tonsil_pair_id %in% used_tonsil_pair_ids) %>%
  arrange(consensus_mu_freq)

if (nrow(remaining_tonsil) > 0 && nrow(remaining_thymus) > 0) {
  for (i in seq_len(nrow(remaining_thymus))) {
    if (!nrow(remaining_tonsil)) break

    thymus_mu_freq <- remaining_thymus$consensus_mu_freq[[i]]
    insert_index <- findInterval(thymus_mu_freq, remaining_tonsil$consensus_mu_freq) + 1L
    candidate_indices <- unique(pmax(1L, pmin(nrow(remaining_tonsil), c(insert_index - 1L, insert_index))))
    best_index <- candidate_indices[
      which.min(abs(remaining_tonsil$consensus_mu_freq[candidate_indices] - thymus_mu_freq))
    ]

    pair_rows[[pair_index]] <- tibble(
      thymus_pair_id = remaining_thymus$thymus_pair_id[[i]],
      thymus_clone_id = remaining_thymus$clone_id[[i]],
      thymus_mu_freq = remaining_thymus$consensus_mu_freq[[i]],
      tonsil_pair_id = remaining_tonsil$tonsil_pair_id[[best_index]],
      tonsil_clone_id = remaining_tonsil$clone_id[[best_index]],
      tonsil_mu_freq = remaining_tonsil$consensus_mu_freq[[best_index]],
      match_method = "nearest_without_replacement"
    )
    remaining_tonsil <- remaining_tonsil[-best_index, , drop = FALSE]
    pair_index <- pair_index + 1L
  }
}

shm_pairing <- bind_rows(pair_rows) %>%
  mutate(
    abs_mu_freq_diff = abs(thymus_mu_freq - tonsil_mu_freq),
    selection_pair_id = row_number()
  )

shm_match_tolerance <- 0.01
shm_pairing <- shm_pairing %>%
  mutate(keep_pair = abs_mu_freq_diff <= shm_match_tolerance)

paired_clone_ids <- bind_rows(
  shm_pairing %>%
    filter(keep_pair) %>%
    transmute(
      selection_pair_id,
      tissue = "thymus",
      clone_id = thymus_clone_id
    ),
  shm_pairing %>%
    filter(keep_pair) %>%
    transmute(
      selection_pair_id,
      tissue = "tonsil",
      clone_id = tonsil_clone_id
    )
)

consensus_paired_shm <- consensus_db %>%
  inner_join(paired_clone_ids, by = c("tissue", "clone_id")) %>%
  mutate(baseline_group = paste0(tissue, "_shm_matched"))

write_tsv(
  shm_pairing,
  file.path(output_dir, "baseline_nearest_shm_clone_pairs.tsv")
)
write_tsv(
  consensus_paired_shm,
  file.path(output_dir, "baseline_clonal_consensus_nearest_shm_pairs.tsv")
)

if (n_distinct(consensus_paired_shm$tissue) == 2 && nrow(consensus_paired_shm) > 1) {
  baseline_paired_shm <- calcBaseline(
    consensus_paired_shm,
    sequenceColumn = "clonal_sequence",
    germlineColumn = "clonal_germline",
    regionDefinition = IMGT_V,
    testStatistic = "focused",
    juncLengthColumn = "junction_length",
    nproc = 8
  )

  baseline_paired_shm_grouped <- groupBaseline(
    baseline_paired_shm,
    groupBy = "baseline_group",
    nproc = 8
  )
  baseline_paired_shm_tests <- testBaseline(
    baseline_paired_shm_grouped,
    groupBy = "baseline_group"
  )

  saveRDS(
    baseline_paired_shm,
    file.path(output_dir, "baseline_by_clone_nearest_shm_pairs.rds")
  )
  saveRDS(
    baseline_paired_shm_grouped,
    file.path(output_dir, "baseline_grouped_nearest_shm_pairs.rds")
  )
  write_tsv(
    as_tibble(baseline_paired_shm_tests),
    file.path(output_dir, "baseline_nearest_shm_pair_tests.tsv")
  )

  pdf(
    file.path(output_dir, "baseline_density_nearest_shm_pairs.pdf"),
    width = 7,
    height = 5
  )
  print(
    plotBaselineDensity(
      baseline_paired_shm_grouped,
      idColumn = "baseline_group",
      groupColumn = "baseline_group",
      colorElement = "id",
      title = "BASELINe selection pressure in nearest-SHM clone pairs",
      sigmaLimits = c(-3, 3),
      silent = TRUE
    )
  )
  dev.off()

  png(
    file.path(output_dir, "baseline_density_nearest_shm_pairs.png"),
    width = 1800,
    height = 1300,
    res = 220
  )
  print(
    plotBaselineDensity(
      baseline_paired_shm_grouped,
      idColumn = "baseline_group",
      groupColumn = "baseline_group",
      colorElement = "id",
      title = "BASELINe selection pressure in nearest-SHM clone pairs",
      sigmaLimits = c(-3, 3),
      silent = TRUE
    )
  )
  dev.off()
}

clone_counts <- consensus_db %>%
  count(tissue, name = "n_consensus_clones") %>%
  left_join(
    consensus_common_shm %>%
      count(tissue, name = "n_common_shm_range_clones"),
    by = "tissue"
  ) %>%
  left_join(
    consensus_paired_shm %>%
      count(tissue, name = "n_nearest_shm_matched_clones"),
    by = "tissue"
  ) %>%
  mutate(
    n_common_shm_range_clones = coalesce(n_common_shm_range_clones, 0L),
    n_nearest_shm_matched_clones = coalesce(n_nearest_shm_matched_clones, 0L)
  )

write_tsv(
  clone_counts,
  file.path(output_dir, "baseline_clone_counts.tsv")
)

write_lines(
  c(
    "BASELINe selection pressure analysis",
    paste0("Output directory: ", output_dir),
    paste0("Total consensus clones: ", nrow(consensus_db)),
    paste0("Shared SHM range: ", signif(shared_shm_min, 4), " to ", signif(shared_shm_max, 4)),
    paste0("Nearest-SHM matching tolerance: ", shm_match_tolerance),
    paste0("Nearest-SHM matched clone records: ", nrow(consensus_paired_shm))
  ),
  file.path(output_dir, "run_summary.txt")
)

# Store the per-tissue consensus input + sigma summary back into each object so
# the results travel with the object, then re-save a baseline-annotated object.
# (The grouped BASELINe S4 object spans both tissues; only the per-tissue tables
# are attached per object.)
thymus_obj <- setAnalysis(thymus_obj, "baseline_consensus_input",
                          dplyr::filter(consensus_db, tissue == "thymus"))
thymus_obj <- setAnalysis(thymus_obj, "baseline_sigma_tissue",
                          dplyr::filter(as_tibble(baseline_tissue_sigma), baseline_group == "thymus"))
tonsil_obj <- setAnalysis(tonsil_obj, "baseline_consensus_input",
                          dplyr::filter(consensus_db, tissue == "tonsil"))
tonsil_obj <- setAnalysis(tonsil_obj, "baseline_sigma_tissue",
                          dplyr::filter(as_tibble(baseline_tissue_sigma), baseline_group == "tonsil"))
saveSIRUP(thymus_obj, file.path(output_dir, "thymus_sirup_baseline.rds"))
saveSIRUP(tonsil_obj, file.path(output_dir, "tonsil_sirup_baseline.rds"))

message("Finished BASELINe selection-pressure script.")
message("Outputs written to: ", output_dir)
