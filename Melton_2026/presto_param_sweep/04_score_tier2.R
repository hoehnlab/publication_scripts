# Score every tier-1 cell.
#
# The definition of a "quality sequence" is deliberately NOT fixed here. This
# script writes one compact per-sequence metrics table per cell, so any
# definition can be applied afterwards without re-running pRESTO. It also writes
# a convenience tier-2 grid and a summary table (summary_stats.csv).

source(file.path(Sys.getenv("ANALYSIS_ROOT"), "presto_param_sweep/00_config.R"))

devtools::load_all(Sys.getenv("SIRUP_PATH"), quiet = TRUE)
library(dplyr)
library(stringr)
library(data.table)

cells <- read.csv(file.path(results_dir, "tier1_cells.csv"), stringsAsFactors = FALSE)
cells$exists <- file.exists(cells$db_pass)
message(sum(cells$exists), " of ", nrow(cells), " cells have a db_pass file.")
cells <- cells[cells$exists, ]
stopifnot(nrow(cells) > 0)

metrics_dir <- file.path(results_dir, "per_sequence_metrics")
dir.create(metrics_dir, recursive = TRUE, showWarnings = FALSE)

per_cell <- vector("list", nrow(cells))
tier2    <- vector("list", nrow(cells))

for (i in seq_len(nrow(cells))) {
  cell <- cells[i, ]
  tag <- cell_tag(cell$platform, cell$sample, cell$identity, cell$consensus_freq)
  message("[", i, "/", nrow(cells), "] ", tag)

  db <- as.data.frame(data.table::fread(cell$db_pass))

  # --- consensus_count, resolved defensively -----------------------------
  # MakeDb.py only writes this column when the field-value delimiter is `=`.
  # Never let a count filter pass silently.
  if (!"consensus_count" %in% names(db) || all(is.na(db$consensus_count))) {
    db$consensus_count <- as.integer(str_match(db$sequence_id, "CONSCOUNT[:=]([0-9]+)")[, 2])
  }
  if (all(is.na(db$consensus_count))) {
    stop("Cannot resolve consensus_count for ", cell$db_pass)
  }

  # --- support_count: what the quality floor is applied to ---------------
  # On the umi_support arm a consensus is built from MOLECULES, so
  # consensus_count counts molecules and the floor belongs on the summed read
  # support instead. That is cc_bc_umi, which MakeDb writes as a column because
  # the field-value delimiter is `=`; the header is a fallback.
  if (arm == "umi_support") {
    if (!"cc_bc_umi" %in% names(db) || all(is.na(db$cc_bc_umi))) {
      db$cc_bc_umi <- as.integer(str_match(db$sequence_id, "CC_BC_UMI[:=]([0-9]+)")[, 2])
    }
    if (all(is.na(db$cc_bc_umi))) {
      stop("Cannot resolve cc_bc_umi for ", cell$db_pass)
    }
    db$support_count <- as.integer(db$cc_bc_umi)
  } else {
    db$support_count <- as.integer(db$consensus_count)
  }

  # --- spatial ID, recovered from the `set`-merged header ----------------
  # parse_act = "set" writes `<cluster>,<spatial_id>`, so the spatial ID is the
  # token after the first comma.
  db$spatial_id <- str_match(db$sequence_id, "^[^,]*,([^|,]+)")[, 2]
  db$cluster_id <- str_match(db$sequence_id, "^([^,]*),")[, 2]
  frac_bad_bc <- mean(!grepl(cell$barcode_regex, db$spatial_id), na.rm = TRUE)

  # --- quality metric columns -------------------------------------------
  db$v_sequence_length <- db$v_sequence_end - db$v_sequence_start + 1L
  db$j_sequence_length <- db$j_sequence_end - db$j_sequence_start + 1L
  db <- addSequenceQualityMetrics(db)
  db$is_productive <- db$productive %in% c(TRUE, "TRUE", "T")

  keep_cols <- intersect(c(
    "sequence_id", "spatial_id", "cluster_id", "locus", "is_productive",
    "consensus_count", "support_count", "v_sequence_length", "j_sequence_length",
    "junction_length", "junction", "junction_aa", "v_call", "j_call",
    "non_N_nucleotide_prop", "max_gap_length", "opening_gap_length"
  ), names(db))
  slim <- db[, keep_cols, drop = FALSE]
  slim$seq_len_nt <- nchar(gsub("[.-]", "", db$sequence_alignment))
  data.table::fwrite(slim, file.path(metrics_dir, paste0(tag, ".tsv.gz")), sep = "\t")

  # --- cell-level descriptives (no quality definition applied) -----------
  igh <- db[db$locus == locus_val, ]
  per_cell[[i]] <- data.frame(
    platform = cell$platform, sample = cell$sample,
    identity = cell$identity, frequency = cell$consensus_freq,
    num_seqs = nrow(igh),
    num_productive = sum(igh$is_productive),
    prop_productive = mean(igh$is_productive),
    mean_length = mean(nchar(gsub("[.-]", "", igh$sequence_alignment)), na.rm = TRUE),
    mean_N_per_seq = mean(str_count(igh$sequence_alignment, "N"), na.rm = TRUE),
    prop_N_per_seq = mean(1 - igh$non_N_nucleotide_prop, na.rm = TRUE),
    mean_num_consensus_seq_per_site = nrow(igh) / length(unique(igh$spatial_id)),
    mean_num_seqs_per_consensus = mean(igh$consensus_count, na.rm = TRUE),
    n_spatial_ids = length(unique(igh$spatial_id)),
    singleton_rate = mean(igh$consensus_count == 1, na.rm = TRUE),
    frac_unparsed_barcode = frac_bad_bc,
    # G3: cluster fragmentation. 1.0 means one cluster per (spot, junction).
    mean_clusters_per_spot_junction = igh %>%
      filter(!is.na(junction), junction != "") %>%
      count(spatial_id, junction, name = "n_rows") %>%
      summarise(m = mean(n_rows)) %>% pull(m),
    # G2: within-spot junction concordance.
    within_spot_junction_concordance = igh %>%
      filter(!is.na(junction), junction != "") %>%
      group_by(spatial_id) %>% filter(n() >= 2) %>%
      summarise(top = max(tapply(consensus_count, junction, sum)) /
                       sum(consensus_count), .groups = "drop") %>%
      summarise(m = mean(top)) %>% pull(m),
    stringsAsFactors = FALSE
  )

  # --- tier-2 convenience grid ------------------------------------------
  g <- expand.grid(
    length_tier = names(length_tiers),
    min_consensus_count = min_consensus_count_grid,
    max_opening_gap = max_opening_gap_grid,
    max_gap_length = max_gap_length_grid,
    stringsAsFactors = FALSE
  )
  g$n_quality <- NA_integer_
  g$n_spots_called <- NA_integer_
  for (k in seq_len(nrow(g))) {
    lt <- length_tiers[[g$length_tier[k]]]
    ok <- igh$is_productive &
      !is.na(igh$support_count) & igh$support_count >= g$min_consensus_count[k] &
      igh$v_sequence_length >= lt[["v"]] &
      igh$j_sequence_length >= lt[["j"]] &
      igh$junction_length   >= lt[["junction"]] &
      igh$opening_gap_length <= g$max_opening_gap[k] &
      igh$max_gap_length     <= g$max_gap_length[k]
    ok[is.na(ok)] <- FALSE
    g$n_quality[k] <- sum(ok)
    g$n_spots_called[k] <- length(unique(igh$spatial_id[ok]))
  }
  tier2[[i]] <- cbind(
    platform = cell$platform, sample = cell$sample, identity = cell$identity,
    frequency = cell$consensus_freq, g
  )

  rm(db, igh, slim); gc(verbose = FALSE)
}

summary_stats <- bind_rows(per_cell)
sweep_metrics <- bind_rows(tier2)

write.csv(summary_stats, file.path(results_dir, "summary_stats.csv"), row.names = FALSE)
write.csv(sweep_metrics, file.path(results_dir, "sweep_metrics.csv"), row.names = FALSE)

# --- gap and length distributions, for choosing thresholds later ----------
gap_dist <- lapply(list.files(metrics_dir, full.names = TRUE), function(f) {
  d <- data.table::fread(f)
  q <- c(0.5, 0.9, 0.95, 0.99, 0.999, 1)
  data.frame(
    cell = sub("\\.tsv\\.gz$", "", basename(f)),
    metric = rep(c("max_gap_length", "opening_gap_length", "seq_len_nt"), each = length(q)),
    quantile = rep(q, 3),
    value = c(quantile(d$max_gap_length, q, na.rm = TRUE),
              quantile(d$opening_gap_length, q, na.rm = TRUE),
              quantile(d$seq_len_nt, q, na.rm = TRUE))
  )
}) %>% bind_rows()
write.table(gap_dist, file.path(results_dir, "gap_distributions.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

message("Wrote summary_stats.csv (", nrow(summary_stats), " cells), sweep_metrics.csv (",
        nrow(sweep_metrics), " rows), and per-sequence metrics for ",
        length(list.files(metrics_dir)), " cells.")
