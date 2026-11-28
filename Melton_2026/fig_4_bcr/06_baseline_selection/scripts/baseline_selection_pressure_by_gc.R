#!/usr/bin/env Rscript

# Quantify BASELINe selection pressure for clone-by-GC consensus sequences.
#
# The consensus unit is clone_id x sample x polygon_id. A clone
# represented in two different GCs (even across sections) contributes separate
# consensus sequences, so selection is estimated within each GC separately.
#
# NAMESPACING: a clone+GC unit is keyed by (clone_id, sample,
# polygon_id). polygon_id here is a globally-unique,
# section-tagged id (it contains underscores, e.g. "<section>_gc3"), so a
# regex split of a pasted composite key would MIS-parse it. Instead
# we carry sample, polygon_id and clone_id through collapseClones() as `fields`
# and read them straight back -- no string surgery. collapseClones groups by
# cloneColumn x fields, and each polygon_clone_id maps to exactly one
# (tissue, sample, polygon_id, clone_id).
#
# Produces by_gc/baseline_polygon.rds, consumed by step 13.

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

message("Starting clone-by-GC BASELINe selection pressure analysis")

paths_file <- Sys.getenv("MS_FIG3_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R"))
if (!file.exists(paths_file)) paths_file <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R")
source(paths_file)
if (identical(Sys.getenv("SIRUP_INSTALLED", ""), "1")) library(SIRUP) else devtools::load_all(sirup_path, quiet = TRUE)
set.seed(74727L)  # reproducibility seed (SIRUP)

output_dir <- baseline_by_gc_dir
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

message("SIRUP path: ", sirup_path)
message("Output directory: ", output_dir)
message("IMGT directory: ", imgt_path)

germline_refs <- readIMGT(imgt_path)

# ---- In-object receptor source: combined AIRR (with mu_freq from step 05) ----
thymus_obj <- readSIRUP(file.path(shm_dir, "thymus_sirup_shm.rds"))
tonsil_obj <- readSIRUP(file.path(shm_dir, "tonsil_sirup_shm.rds"))

tonsil_bcr <- getReceptors(tonsil_obj, slot = "bcr") %>%
  as.data.frame() %>%
  mutate(tissue = "tonsil")
thymus_bcr <- getReceptors(thymus_obj, slot = "bcr") %>%
  as.data.frame() %>%
  mutate(tissue = "thymus")

# Create germlines by the original clone assignment
tonsil_bcr <- createGermlines(
  tonsil_bcr,
  germline_refs,
  id = "tissue_seq_id",
  clone = "clone_id",
  nproc = 8
)

thymus_bcr <- createGermlines(
  thymus_bcr,
  germline_refs,
  id = "tissue_seq_id",
  clone = "clone_id",
  nproc = 8
)

# Make a clone-by-sample-by-GC ID and only keep BCRs inside GC polygons
tonsil_bcr_gc <- tonsil_bcr %>%
  filter(!is.na(polygon_id), polygon_id != "") %>%
  mutate(
    polygon_id = as.character(polygon_id),
    sample = as.character(sample),
    clone_id = as.character(clone_id),
    polygon_clone_id = paste(clone_id, sample, polygon_id, sep = "__")
  )

thymus_bcr_gc <- thymus_bcr %>%
  filter(!is.na(polygon_id), polygon_id != "") %>%
  mutate(
    polygon_id = as.character(polygon_id),
    sample = as.character(sample),
    clone_id = as.character(clone_id),
    polygon_clone_id = paste(clone_id, sample, polygon_id, sep = "__")
  )

message("Tonsil GC sequences retained: ", nrow(tonsil_bcr_gc))
message("Thymus GC sequences retained: ", nrow(thymus_bcr_gc))
message("Tonsil clone-GC units: ", n_distinct(tonsil_bcr_gc$polygon_clone_id))
message("Thymus clone-GC units: ", n_distinct(thymus_bcr_gc$polygon_clone_id))

write_tsv(
  tonsil_bcr_gc %>%
    count(sample, polygon_id, name = "n_sequences") %>%
    arrange(sample, polygon_id),
  file.path(output_dir, "tonsil_gc_sequence_counts_for_baseline.tsv")
)

write_tsv(
  thymus_bcr_gc %>%
    count(sample, polygon_id, name = "n_sequences") %>%
    arrange(sample, polygon_id),
  file.path(output_dir, "thymus_gc_sequence_counts_for_baseline.tsv")
)

# Collapse clones while keeping separate in each polygon and sample. clone_id,
# sample and polygon_id are carried as `fields` (constant within each
# polygon_clone_id, so grouping is unchanged) and read straight back -- no
# composite-key string parsing.
tonsil_consensus <- collapseClones(
  tonsil_bcr_gc,
  cloneColumn = "polygon_clone_id",
  sequenceColumn = "sequence_alignment",
  germlineColumn = "germline_alignment_d_mask",
  muFreqColumn = "mu_freq",
  regionDefinition = IMGT_V,
  method = "thresholdedFreq",
  minimumFrequency = 0.6,
  includeAmbiguous = FALSE,
  breakTiesStochastic = FALSE,
  nproc = 8,
  fields = c("tissue", "sample", "polygon_id", "clone_id")
)

thymus_consensus <- collapseClones(
  thymus_bcr_gc,
  cloneColumn = "polygon_clone_id",
  sequenceColumn = "sequence_alignment",
  germlineColumn = "germline_alignment_d_mask",
  muFreqColumn = "mu_freq",
  regionDefinition = IMGT_V,
  method = "thresholdedFreq",
  minimumFrequency = 0.6,
  includeAmbiguous = FALSE,
  breakTiesStochastic = FALSE,
  nproc = 8,
  fields = c("tissue", "sample", "polygon_id", "clone_id")
)

# Bind these together. sample, polygon_id and clone_id come back directly from
# the collapse `fields`, so no composite-key parsing is needed.
consensus_db <- bind_rows(
  as_tibble(tonsil_consensus),
  as_tibble(thymus_consensus)
) %>%
  mutate(
    tissue = as.character(tissue),
    sample = as.character(sample),
    polygon_id = as.character(polygon_id),
    clone_id = as.character(clone_id),
    polygon_clone_id = as.character(polygon_clone_id),
    polygon_plot_id = paste(sample, "GC", polygon_id),
    baseline_group = tissue
  ) %>%
  filter(
    !is.na(clonal_sequence),
    !is.na(clonal_germline),
    !is.na(junction_length)
  )
message("Consensus clone-GC units retained for BASELINe: ", nrow(consensus_db))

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
  file.path(output_dir, "baseline_clone_gc_consensus_input.tsv")
)
saveRDS(
  consensus_db,
  file.path(output_dir, "baseline_clone_gc_consensus_input.rds")
)

# Run BASELINe on the clone-by-GC consensus sequences
baseline_clone_gc <- calcBaseline(
  consensus_db,
  sequenceColumn = "clonal_sequence",
  germlineColumn = "clonal_germline",
  testStatistic = "focused",
  regionDefinition = IMGT_V,
  juncLengthColumn = "junction_length",
  nproc = 8
)

saveRDS(
  baseline_clone_gc,
  file.path(output_dir, "baseline_clone_gc.rds")
)

# Group by sample x GC so each density summarizes all clone-GC consensus
# sequences in that polygon.
baseline_polygon <- groupBaseline(
  baseline_clone_gc,
  groupBy = c("tissue", "sample", "polygon_id", "polygon_plot_id"),
  nproc = 8
)

saveRDS(
  baseline_polygon,
  file.path(output_dir, "baseline_polygon.rds")
)

clone_gc_summary <- consensus_db %>%
  transmute(
    tissue,
    sample,
    clone_id,
    polygon_id,
    polygon_plot_id,
    polygon_clone_id,
    junction_length,
    consensus_mu_freq
  )

polygon_summary <- clone_gc_summary %>%
  count(tissue, sample, polygon_id, polygon_plot_id, name = "n_clone_gc_consensus_units") %>%
  arrange(tissue, sample, polygon_id)

write_tsv(
  clone_gc_summary,
  file.path(output_dir, "baseline_clone_gc_summary.tsv")
)

write_tsv(
  polygon_summary,
  file.path(output_dir, "baseline_polygon_summary.tsv")
)

thymus_polygon_plot_ids <- polygon_summary %>%
  filter(tissue == "thymus") %>%
  distinct(polygon_plot_id) %>%
  arrange(polygon_plot_id) %>%
  pull(polygon_plot_id)

tonsil_polygon_plot_ids <- polygon_summary %>%
  filter(tissue == "tonsil") %>%
  distinct(polygon_plot_id) %>%
  arrange(polygon_plot_id) %>%
  pull(polygon_plot_id)

thymus_polygon_colors <- character(0)
if (length(thymus_polygon_plot_ids) > 0) {
  thymus_polygon_colors <- setNames(
    grDevices::colorRampPalette(c("#F4CCCC", "#C44E52"))(length(thymus_polygon_plot_ids)),
    thymus_polygon_plot_ids
  )
}

tonsil_polygon_colors <- character(0)
if (length(tonsil_polygon_plot_ids) > 0) {
  tonsil_polygon_colors <- setNames(
    grDevices::colorRampPalette(c("#CFE2F3", "#4C72B0"))(length(tonsil_polygon_plot_ids)),
    tonsil_polygon_plot_ids
  )
}

polygon_plot_colors <- c(thymus_polygon_colors, tonsil_polygon_colors)

pdf(file.path(output_dir, "baseline_density_by_polygon_combined.pdf"), width = 9, height = 6)
print(
  plotBaselineDensity(
    baseline_polygon,
    idColumn = "polygon_plot_id",
    colorElement = "id",
    colorValues = polygon_plot_colors,
    title = "BASELINe selection pressure by GC, all GCs together",
    facetBy = "region",
    sigmaLimits = c(-3, 3),
    silent = TRUE
  ) +
    ggplot2::guides(color = "none")
)
dev.off()

png(
  file.path(output_dir, "baseline_density_by_polygon_combined.png"),
  width = 2200,
  height = 1500,
  res = 220
)
print(
  plotBaselineDensity(
    baseline_polygon,
    idColumn = "polygon_plot_id",
    colorElement = "id",
    colorValues = polygon_plot_colors,
    title = "BASELINe selection pressure by GC, all GCs together",
    facetBy = "region",
    sigmaLimits = c(-3, 3),
    silent = TRUE
  ) +
    ggplot2::guides(color = "none")
)
dev.off()

pdf(file.path(output_dir, "baseline_density_by_polygon_separated.pdf"), width = 11, height = 8)
print(
  plotBaselineDensity(
    baseline_polygon,
    idColumn = "polygon_plot_id",
    groupColumn = "tissue",
    colorElement = "id",
    colorValues = polygon_plot_colors,
    title = "BASELINe selection pressure by GC, tissue x region",
    facetBy = "group",
    sigmaLimits = c(-3, 3),
    silent = TRUE
  ) +
    ggplot2::facet_grid(tissue ~ region) +
    ggplot2::guides(color = "none", linetype = "none")
)
dev.off()

png(
  file.path(output_dir, "baseline_density_by_polygon_separated.png"),
  width = 2600,
  height = 1900,
  res = 220
)
print(
  plotBaselineDensity(
    baseline_polygon,
    idColumn = "polygon_plot_id",
    groupColumn = "tissue",
    colorElement = "id",
    colorValues = polygon_plot_colors,
    title = "BASELINe selection pressure by GC, tissue x region",
    facetBy = "group",
    sigmaLimits = c(-3, 3),
    silent = TRUE
  ) +
    ggplot2::facet_grid(tissue ~ region) +
    ggplot2::guides(color = "none", linetype = "none")
)
dev.off()

write_lines(
  c(
    "Clone-by-GC BASELINe selection pressure analysis",
    paste0("Output directory: ", output_dir),
    paste0("Clone-GC consensus units: ", nrow(consensus_db)),
    paste0("Sample-GC groups: ", nrow(polygon_summary))
  ),
  file.path(output_dir, "run_summary.txt")
)

# Store the per-tissue clone-by-GC consensus units back into each object.
thymus_obj <- setAnalysis(thymus_obj, "baseline_clone_gc_consensus",
                          dplyr::filter(consensus_db, tissue == "thymus"))
tonsil_obj <- setAnalysis(tonsil_obj, "baseline_clone_gc_consensus",
                          dplyr::filter(consensus_db, tissue == "tonsil"))
saveSIRUP(thymus_obj, file.path(output_dir, "thymus_sirup_baseline_by_gc.rds"))
saveSIRUP(tonsil_obj, file.path(output_dir, "tonsil_sirup_baseline_by_gc.rds"))

message("Finished clone-by-GC BASELINe selection pressure analysis")
message("Outputs written to: ", output_dir)
