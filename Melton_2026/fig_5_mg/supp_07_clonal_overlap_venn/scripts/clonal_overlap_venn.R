#!/usr/bin/env Rscript

# Supp figure: B cell clonal overlap among (1) spatial thymus BCRs (thy2), (2) bulk
# thymus BCRs from thy2, and (3) bulk thymus BCRs from thy3. Pool all three and
# cluster them together (hierarchicalClones, threshold 0.1 -- same recipe as the
# main object build), then count EXPANDED (>1 BCR) clones per set and the overlaps
# for a 3-set Venn. Same-patient (spatial thy2 + bulk thy2) clones should overlap
# much more than different-patient (anything with thy3).

suppressPackageStartupMessages({
  library(dplyr); library(stringr); library(tibble); library(airr); library(scoper)
})
source(file.path(Sys.getenv("ANALYSIS_ROOT"), "fig_5_mg/00_shared/scripts/paths_ms.R"))
devtools::load_all(sirup_path, quiet = TRUE)
out_dir <- fig5ms_analysis_dir("supp_07_clonal_overlap_venn")
set.seed(20260930)

# ---- 1. spatial thymus BCRs (thy2), same reader/QC as build_from_raw ----
read_spatial <- function(path, ts, samp) {
  airr::read_rearrangement(path) %>%
    mutate(sequence_id = sub("^([0-9]+),(.+)$", "\\2_\\1", sequence_id)) %>%
    extractSpatialIds(id = "sequence_id", spatial_id = "barcode_10x", regex = "^([ACGT]{16})_[0-9]+$") %>%
    mutate(tissue_sample = ts, sample = samp, barcode_10x = paste0(barcode_10x, "-1"))
}
sp <- bind_rows(read_spatial(kh01_bcr_db_pass, "visium_thymus_KH01", "mg_thymus_slice1"),
                read_spatial(kh02_bcr_db_pass, "visium_thymus_KH02", "mg_thymus_slice2"))

# ---- 2. bulk thymus: thy2 (files 17, 45) + thy3 (file 41) ----
thy2_bulk <- c(bulk_thymus_1 = "17_formatted_airr.tsv", bulk_thymus_2 = "45_formatted_airr.tsv")
thy3_bulk <- c(bulk_thy3 = "41_formatted_airr.tsv")
read_bulk <- function(files) bind_rows(lapply(names(files), function(s)
  airr::read_rearrangement(file.path(bulk_airr_dir, files[[s]])) %>% as.data.frame() %>%
    mutate(tissue_sample = s, sample = s)))
bulk <- bind_rows(read_bulk(thy2_bulk), read_bulk(thy3_bulk))

# ---- 3. pool + QC (identical to build_from_raw) ----
drop_ids <- c("clone_id", "tissue_seq_id", "clone_subgroup", "germline_alignment_d_mask")
common <- union(setdiff(intersect(colnames(sp), colnames(bulk)), drop_ids), c("tissue_sample", "sample"))
pooled <- bind_rows(sp[, union(common, "barcode_10x")],
                    bulk[, common] %>% mutate(barcode_10x = NA_character_))
pooled <- pooled %>%
  filter(productive) %>%
  mutate(resolved_length = str_count(sequence_alignment, "[ACGT]")) %>%
  filter(resolved_length >= 250, locus == "IGH",
         !is.na(v_call), v_call != "", !is.na(j_call), j_call != "", !is.na(junction), junction != "") %>%
  filter(!grepl("[^ACGTacgt]", junction)) %>%
  mutate(tissue_seq_id = paste0(tissue_sample, "_", sequence_id))
message("pooled sequences after QC: ", nrow(pooled)); print(table(pooled$tissue_sample))

# ---- 4. cluster all three sets together ----
pooled <- hierarchicalClones(pooled, threshold = 0.1, summarize_clones = FALSE, nproc = 8)
pooled$clone_id <- as.character(pooled$clone_id)
message("clones called: ", dplyr::n_distinct(pooled$clone_id))

# ---- 5. set membership + expanded (>1 BCR) clones ----
pooled <- pooled %>% mutate(set = case_when(
  tissue_sample %in% c("visium_thymus_KH01", "visium_thymus_KH02") ~ "Spatial",
  tissue_sample %in% c("bulk_thymus_1", "bulk_thymus_2")           ~ "Bulk_thy2",
  tissue_sample == "bulk_thy3"                                     ~ "Bulk_thy3"))
clone_size <- pooled %>% count(clone_id, name = "size")
expanded <- clone_size$clone_id[clone_size$size > 1]
in_set <- function(s) unique(pooled$clone_id[pooled$set == s])
S  <- intersect(in_set("Spatial"),   expanded)
B2 <- intersect(in_set("Bulk_thy2"), expanded)
B3 <- intersect(in_set("Bulk_thy3"), expanded)

# ---- 6. Venn region counts (exclusive) ----
abc <- length(Reduce(intersect, list(S, B2, B3)))
ab  <- length(setdiff(intersect(S, B2), B3))
ac  <- length(setdiff(intersect(S, B3), B2))
bc  <- length(setdiff(intersect(B2, B3), S))
a   <- length(setdiff(S,  union(B2, B3)))
b   <- length(setdiff(B2, union(S, B3)))
c3  <- length(setdiff(B3, union(S, B2)))

cat(sprintf("\nExpanded-clone set sizes: Spatial=%d  Bulk_thy2=%d  Bulk_thy3=%d\n",
            length(S), length(B2), length(B3)))
cat(sprintf("Regions (exclusive): a(S only)=%d b(B2 only)=%d c(B3 only)=%d  ab=%d ac=%d bc=%d  abc=%d\n",
            a, b, c3, ab, ac, bc, abc))
pctmin <- function(x, s1, s2) 100 * x / min(length(s1), length(s2))
cat(sprintf("%% of smaller sample -- EXCLUSIVE regions: S^B2=%.1f  S^B3=%.1f  B2^B3=%.1f  all3=%.1f\n",
            pctmin(ab, S, B2), pctmin(ac, S, B3), pctmin(bc, B2, B3),
            100 * abc / min(length(S), length(B2), length(B3))))
cat(sprintf("%% of smaller sample -- INCLUSIVE lenses: S^B2=%.1f  S^B3=%.1f  B2^B3=%.1f\n",
            pctmin(ab + abc, S, B2), pctmin(ac + abc, S, B3), pctmin(bc + abc, B2, B3)))

write.csv(data.frame(set = c("Spatial", "Bulk_thy2", "Bulk_thy3"),
                     expanded_clones = c(length(S), length(B2), length(B3))),
          file.path(out_dir, "venn_set_sizes.csv"), row.names = FALSE)
write.csv(data.frame(region = c("a_S_only", "b_B2_only", "c_B3_only", "ab", "ac", "bc", "abc"),
                     n = c(a, b, c3, ab, ac, bc, abc)),
          file.path(out_dir, "venn_region_counts.csv"), row.names = FALSE)
saveRDS(list(S = S, B2 = B2, B3 = B3), file.path(out_dir, "venn_clone_sets.rds"))
cat("\nWrote venn tables to ", out_dir, "\nDONE_VENN\n")
