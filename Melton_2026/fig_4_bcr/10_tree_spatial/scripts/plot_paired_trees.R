#!/usr/bin/env Rscript

# Plot paired BCR lineage trees + spatial clone locations from the prepared trees
# written by prepare_paired_trees.R.
#
# There is one MULTI-SAMPLE object per tissue; plotSpatialCloneTreePairs() is
# multi-sample-aware, so we pass the WHOLE tissue object and restrict the spatial
# panel to the job's section with `images = <sample>`. The function keys spatial
# tips by (sample, barcode), so a tip is drawn only on its own section; the tree
# still shows all tips, with Section shape distinguishing the current section from
# "Other sections".
#
# Optional environment filters (comma-separated) to re-plot only part of the set:
#   SIRUP_TREEPLOT_SAMPLE  e.g. mg_thymus_slice2,engblom_tonsil_section_16
#   SIRUP_TREEPLOT_CLONE   e.g. 448,1314

suppressPackageStartupMessages({
  library(dplyr)
  library(dowser)
})

paths_file <- Sys.getenv("MS_FIG3_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R"))
if (!file.exists(paths_file)) paths_file <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_4_bcr/00_shared/scripts/paths.R")
source(paths_file)

# The GC-polygon overlay needs the current SIRUP source (the `polygons` argument
# of plotSpatialCloneTreePairs). Prefer the installed package only if it already
# has that argument; otherwise load the source in-session.
if (identical(Sys.getenv("SIRUP_INSTALLED", ""), "1") &&
    requireNamespace("SIRUP", quietly = TRUE) &&
    "polygons" %in% names(formals(SIRUP::plotSpatialCloneTreePairs))) {
  library(SIRUP)
} else {
  devtools::load_all(sirup_path, quiet = TRUE)
set.seed(74727L)  # reproducibility seed (SIRUP)
}
output_dir <- tree_spatial_dir

cluster_colors <- c(
  "cluster_1" = "#E69F00",
  "cluster_2" = "#56B4E9",
  "cluster_3" = "#009E73",
  "cluster_4" = "#F0E442",
  "cluster_5" = "#0072B2",
  "cluster_6" = "#D55E00"
)

split_env <- function(name) {
  val <- Sys.getenv(name, "")
  if (!nzchar(val)) return(NULL)
  trimws(strsplit(val, ",")[[1]])
}
sample_filter <- split_env("SIRUP_TREEPLOT_SAMPLE")
clone_filter <- split_env("SIRUP_TREEPLOT_CLONE")

plot_jobs <- readRDS(file.path(output_dir, "prepared_paired_trees.rds"))

# One multi-sample SIRUP object per tissue, read once and cached by tissue.
tissue_object_paths <- c(
  thymus = file.path(shm_dir, "thymus_sirup_shm.rds"),
  tonsil = file.path(shm_dir, "tonsil_sirup_shm.rds")
)
sirup_cache <- new.env(parent = emptyenv())
get_sirup <- function(tissue_name) {
  if (is.null(sirup_cache[[tissue_name]])) {
    sirup_cache[[tissue_name]] <- readSIRUP(tissue_object_paths[[tissue_name]])
  }
  sirup_cache[[tissue_name]]
}

for (job in plot_jobs) {
  tissue_name <- job$tissue
  sample_name <- job$sample
  if (!is.null(sample_filter) && !(sample_name %in% sample_filter)) next

  sample_clone_ids <- job$clone_ids
  if (!is.null(clone_filter)) sample_clone_ids <- intersect(sample_clone_ids, clone_filter)
  if (!length(sample_clone_ids)) next

  sample_trees <- job$sample_trees
  section_shapes <- job$section_shapes
  # Pass the whole multi-sample tissue object; the spatial panel is restricted to
  # this section with images = sample_name (plotSpatialCloneTreePairs is
  # multi-sample-aware and keys spatial tips by (sample, barcode)).
  sirup_object <- get_sirup(tissue_name)

  sample_pdf_dir <- file.path(output_dir, paste0(tissue_name, "_", sample_name, "_clone_pages"))
  dir.create(sample_pdf_dir, recursive = TRUE, showWarnings = FALSE)
  sample_page_paths <- character()
  sample_status <- list()

  for (clone_val in sample_clone_ids) {
    message("Plotting ", tissue_name, " / ", sample_name, " / clone ", clone_val)
    clone_pair <- tryCatch(
      plotSpatialCloneTreePairs(
        trees = sample_trees,
        object = sirup_object, slot = "bcr",
        clone_val = clone_val,
        # Restrict the spatial panel to this section of the multi-sample object.
        images = sample_name,
        # GC polygons under the points, low-alpha blue (function defaults).
        polygons = TRUE,
        id = "sequence_id",
        sequence_id = "tissue_seq_id",
        clone = "clone_id",
        color_by = "plot_cluster",
        palette = cluster_colors,
        shape_by = "Section",
        shape_values = section_shapes,
        image_scale = image_scale,
        swap_coords = job$swap_coords,
        zoom = FALSE,
        treescale_position = "midleft",   # scale bar at top-left of each tree
        # Bigger tip points (tree + spatial) and heavier tree branches for the
        # figure; drop the clone title and the Tip-cluster/Section legends
        # (composed figure has none).
        title = FALSE,
        tree_tip_size = 4.5,
        spatial_tip_size = 3.5,
        tree_linewidth = 0.8,
        show_spatial_legend = FALSE,
        nproc = 1
      ),
      error = function(e) {
        warning("Skipping clone ", clone_val, " for ", tissue_name, " / ", sample_name, ": ", conditionMessage(e))
        NULL
      }
    )
    if (length(clone_pair) == 0L) {
      sample_status[[length(sample_status) + 1L]] <- tibble(
        tissue = tissue_name, sample = sample_name,
        clone_id = as.character(clone_val), status = "skipped_empty", pdf_path = NA_character_
      )
      next
    }

    clone_pdf <- file.path(
      sample_pdf_dir,
      paste0("clone_", gsub("[^A-Za-z0-9_.-]+", "_", as.character(clone_val)), ".pdf")
    )
    spatialCloneTreePairsToPDF(
      clone_pair, path = clone_pdf, width = 12, height = 6, rel_widths = c(1.2, 1), nproc = 1
    )
    sample_page_paths <- c(sample_page_paths, clone_pdf)
    sample_status[[length(sample_status) + 1L]] <- tibble(
      tissue = tissue_name, sample = sample_name,
      clone_id = as.character(clone_val), status = "plotted", pdf_path = clone_pdf
    )
    rm(clone_pair)
    gc(verbose = FALSE)
  }

  write.csv(
    bind_rows(sample_status),
    file.path(output_dir, paste0(tissue_name, "_", sample_name, "_top30_plot_status.csv")),
    row.names = FALSE
  )

  if (!length(sample_page_paths)) {
    warning("No valid paired plots were generated for ", tissue_name, " / ", sample_name)
    next
  }

  sample_pdf <- file.path(output_dir, paste0(tissue_name, "_", sample_name, "_top30_tree_spatial_pairs.pdf"))
  combined_ok <- FALSE
  if (requireNamespace("qpdf", quietly = TRUE)) {
    qpdf::pdf_combine(input = sample_page_paths, output = sample_pdf)
    combined_ok <- file.exists(sample_pdf)
  } else if (nzchar(Sys.which("pdfunite"))) {
    system2("pdfunite", c(shQuote(sample_page_paths), shQuote(sample_pdf)))
    combined_ok <- file.exists(sample_pdf)
  } else if (nzchar(Sys.which("gs"))) {
    system2("gs", c("-q", "-dNOPAUSE", "-dBATCH", "-sDEVICE=pdfwrite",
                    paste0("-sOutputFile=", shQuote(sample_pdf)), shQuote(sample_page_paths)))
    combined_ok <- file.exists(sample_pdf)
  }
  if (!combined_ok) {
    warning("Could not combine clone PDFs for ", tissue_name, " / ", sample_name,
            " (no qpdf/pdfunite/gs); per-clone PDFs remain in ", sample_pdf_dir, ".")
  }
}

message("Wrote paired BCR tree/spatial plots to: ", output_dir)
