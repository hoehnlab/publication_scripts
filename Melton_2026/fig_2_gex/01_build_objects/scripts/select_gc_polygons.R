#!/usr/bin/env Rscript
# INTERACTIVE GC polygon selection for the Figure-2 GEX samples.
#
# This is the drawing step that produces the GC polygon vertex CSVs that
# build_fig2_objects.R then reads (via read_gc_vertices -> addPolygons). It opens
# SIRUP's selectSpatialPolygons() Shiny app over AICDA (the GC marker) on each
# sample's processed Seurat and saves vertices to the sample's polygon_path.
# Existing CSVs are reused, never redrawn. No receptors/BCRs are needed --
# selectSpatialPolygons takes a plain Seurat.
#
# USAGE (one sample at a time):
#   Rscript 01_build_objects/scripts/select_gc_polygons.R                 # list status
#   Rscript 01_build_objects/scripts/select_gc_polygons.R <sample> [port] # draw one
#
# The script prints, on startup, the exact host it is running on and the matching
# SSH tunnel command, so you always know where to point your browser.
suppressPackageStartupMessages({ library(Seurat); library(SeuratObject) })
fig2_paths <- Sys.getenv("FIG2_PATHS", file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R"))
if (!file.exists(fig2_paths)) fig2_paths <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R")
source(fig2_paths); load_sirup()

polygon_feature <- "AICDA"   # GC marker used to outline germinal centres
args <- commandArgs(trailingOnly = TRUE)

if (length(args) == 0L) {
  cat("GC polygon status (fig_2_gex):\n")
  for (s in gex_sample_manifest$sample) {
    pp <- gex_sample_manifest$polygon_path[gex_sample_manifest$sample == s]
    cat(sprintf("  %-26s %s\n", s, if (file.exists(pp)) "exists" else "MISSING -> draw"))
  }
  cat("\nTo draw one:  Rscript select_gc_polygons.R <sample> [port]\n")
  quit(save = "no")
}

sample <- args[[1]]
port <- if (length(args) >= 2L) as.integer(args[[2]]) else 8788L
spec <- gex_sample_manifest[gex_sample_manifest$sample == sample, , drop = FALSE]
if (nrow(spec) != 1L) stop("unknown fig2 sample: ", sample, "\nknown: ",
                           paste(gex_sample_manifest$sample, collapse = ", "))

if (file.exists(spec$polygon_path)) {
  message(sample, ": GC polygons already exist at\n  ", spec$polygon_path,
          "\nReusing (not redrawing). Delete that file to redraw.")
  quit(save = "no")
}

message("Loading ", sample, " ...")
seu <- readRDS(spec$object_path)
if (!spec$assay %in% SeuratObject::Assays(seu))
  stop("assay '", spec$assay, "' not in ", sample, " (have: ",
       paste(SeuratObject::Assays(seu), collapse = ", "), ")")

# ---- tell the user exactly where to point the browser ----------------------
host_name <- Sys.info()[["nodename"]]
bar <- strrep("=", 70)
cat("\n", bar, "\n", sep = "")
cat(" Polygon selector for '", sample, "' -- feature ", polygon_feature, "\n", sep = "")
cat(" Running on host : ", host_name, "\n", sep = "")
cat(" Shiny serves on : 0.0.0.0:", port, "\n", sep = "")
cat(" Open an SSH tunnel FROM YOUR LAPTOP that matches this host:\n")
if (grepl("hpc|slurm", host_name)) {
  cat("   Cluster node -> tunnel to this exact node:\n")
  cat("     ssh -L ", port, ":", host_name, ":", port, " <user>@<cluster-login-node>\n", sep = "")
} else {
  cat("   If this is your LOCAL machine: no tunnel needed.\n")
  cat("   If this is a remote server:\n")
  cat("     ssh -L ", port, ":localhost:", port, " <user>@", host_name, "\n", sep = "")
}
cat(" Then open:  http://127.0.0.1:", port, "\n", sep = "")
cat(" (Leave this process running while you draw; Ctrl-C when done.)\n")
cat(bar, "\n\n", sep = "")

dir.create(dirname(spec$polygon_path), recursive = TRUE, showWarnings = FALSE)
selectSpatialPolygons(
  object = seu, assay = spec$assay, layer = spec$layer, feature = polygon_feature,
  image_scale = spec$image_scale, swap_coords = spec$swap_coords,
  save_path = spec$polygon_path, downsample_n = NULL,
  host = "0.0.0.0", port = port, plot_image = TRUE, launch_browser = FALSE)
message("Saved GC polygon vertices to ", spec$polygon_path)
