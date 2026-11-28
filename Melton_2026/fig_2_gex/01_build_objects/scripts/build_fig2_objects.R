#!/usr/bin/env Rscript
# Build the two multi-sample SIRUP objects for the Figure 2 GEX analysis.
#
#   thymus.sirup.rds  = thymus_slice1/2 + yasumizu_hp_1_1/2_1, + thymus IGH AIRR
#   tonsil.sirup.rds  = tonsil_12..32 + badosa_bcll_2_t/14_t, + tonsil IGH AIRR
#
# Each section's Seurat gets `sample`/`slide`/`donor` baked into meta.data so the
# object is self-contained. GC polygons (all sections) + medulla/cortex
# (thymus MG slices only) are stored via addPolygons as ONE combined, region-
# prefixed flat table so GC>medulla>cortex membership is recoverable downstream.
suppressPackageStartupMessages({
  library(dplyr); library(stringr); library(Seurat); library(SeuratObject)
})
fig2_paths <- Sys.getenv("FIG2_PATHS",
  file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R"))
if (!file.exists(fig2_paths)) fig2_paths <- file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_2_gex/00_shared/scripts/fig2_paths.R")
source(fig2_paths)
load_sirup()

# ---- helpers --------------------------------------------------------------
read_gc_vertices <- function(sample) {
  spec <- gex_sample_manifest[gex_sample_manifest$sample == sample, ]
  d <- utils::read.csv(spec$polygon_path, stringsAsFactors = FALSE, check.names = FALSE)
  data.frame(sample = sample, polygon = paste0("gc_", d$polygon),
             x = as.numeric(d$x), y = as.numeric(d$y), stringsAsFactors = FALSE)
}
read_region_vertices <- function(sample, region, files) {
  do.call(rbind, lapply(seq_along(files), function(k) {
    d <- utils::read.csv(file.path(region_poly_root, files[k]), stringsAsFactors = FALSE, check.names = FALSE)
    data.frame(sample = sample, polygon = paste0(region, "_f", k, "_", d$polygon),
               x = as.numeric(d$x), y = as.numeric(d$y), stringsAsFactors = FALSE)
  }))
}

build_object <- function(group) {
  message("\n================ building ", group, " object ================")
  secs <- fig2_sections(group)
  message("sections: ", paste(secs, collapse = ", "))

  # 1. spatial list, with sample/slide/donor baked into meta.data
  spatial <- list()
  for (s in secs) {
    spec <- gex_sample_manifest[gex_sample_manifest$sample == s, ]
    obj <- readRDS(spec$object_path)
    obj$sample <- s
    obj$slide  <- unname(fig2_slide_by_sample[s])
    obj$donor  <- unname(fig2_donor_by_sample[s])
    spatial[[s]] <- obj
    message("  loaded ", s, ": ", ncol(obj), " spots")
    rm(obj); gc(verbose = FALSE)
  }

  # 2. combined IGH AIRR, sample renamed to fig2 ids, 10x barcode derived.
  # The source is a fig_4_bcr base SIRUP object (UMI-based BCRs with
  # in-object clones), so pull its receptor table via getReceptors().
  ai <- fig2_airr[[group]]
  airr <- as.data.frame(getReceptors(readSIRUP(ai$path)))
  airr$sample <- unname(ai$rename[as.character(airr$sample)])
  airr$barcode_10x <- paste0(str_extract(airr$sequence_id, "^[ACGT]+"), "-1")
  n_na <- sum(is.na(airr$sample))
  if (n_na > 0L) stop("unmapped AIRR sample values: ", n_na)
  message("  AIRR rows: ", nrow(airr), " across ", paste(sort(unique(airr$sample)), collapse = ", "))

  # 3. construct the SIRUP object
  obj <- createSIRUP(
    spatial     = spatial,
    receptors   = airr,
    spatial_id  = "barcode_10x",
    sample_id      = "sample",
    clone       = "clone_id",
    locus       = "locus",
    count       = "consensus_count",
    image_scale = "hires",
    swap_coords = FALSE
  )

  # 4. combined, region-prefixed polygon table (GC for all; +medulla/cortex thymus)
  poly <- do.call(rbind, lapply(secs, read_gc_vertices))
  if (group == "thymus") {
    for (s in names(fig2_thy_region_cfg)) {
      cfg <- fig2_thy_region_cfg[[s]]
      poly <- rbind(poly,
                    read_region_vertices(s, "medulla", cfg$medulla),
                    read_region_vertices(s, "cortex",  cfg$cortex))
    }
  }
  obj <- addPolygons(obj, polygons = poly)

  # 5. save
  out <- fig2_object_path(group)
  saveSIRUP(obj, out)
  message("  saved: ", out)

  # 6. sanity report
  print(summary(obj))
  message("  spatialSamples: ", paste(spatialSamples(obj), collapse = ", "))
  for (s in spatialSamples(obj)) {
    lab <- fig2_region_labels(getSpatial(obj, s)[[]])
    tab <- table(factor(lab, levels = c("gc", "medulla", "cortex")), useNA = "no")
    message("    ", s, " -> gc=", tab[["gc"]], " medulla=", tab[["medulla"]], " cortex=", tab[["cortex"]],
            " (spots=", ncol(getSpatial(obj, s)), ")")
  }
  invisible(obj)
}

for (grp in c("thymus", "tonsil")) build_object(grp)
message("\nDONE building both objects.")
