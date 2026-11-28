# Build the tidy table behind the parameter-sweep supplemental figure.
#
# Scores every cell of both sweeps (BCR/IGH and TCR/TRB) under the agreed
# quality definition, across ALL identities. Note that Visium is scored at every
# identity here even though 1.0 is the recommended value on principle: the
# figure should show the curve the decision was made against, not hide it.

library(dplyr)
library(data.table)

sweep_root <- file.path(Sys.getenv("ANALYSIS_ROOT"), "presto_param_sweep")
out <- list()

for (ch in c("bcr", "trb")) {
  Sys.setenv(SIRUP_SWEEP_CHAIN = ch)
  source(file.path(sweep_root, "00_config.R"), local = TRUE)

  cells <- read.csv(file.path(results_dir, "tier1_cells.csv"), stringsAsFactors = FALSE)
  md <- file.path(results_dir, "per_sequence_metrics")

  for (i in seq_len(nrow(cells))) {
    cl <- cells[i, ]
    f <- file.path(md, paste0(cell_tag(cl$platform, cl$sample, cl$identity, cl$consensus_freq), ".tsv.gz"))
    if (!file.exists(f)) next
    d <- fread(f)[locus == locus_val]

    # Structural bar, shared by both chains; only the gap ceiling differs,
    # because IMGT pads IGHV (6/9/12) and TRBV (18/21) by different amounts.
    support <- if ("support_count" %in% names(d)) d$support_count else d$consensus_count
    ok <- d$is_productive &
      !is.na(support) & support >= 2 &
      d$v_sequence_length >= 250 & d$j_sequence_length >= 30 &
      d$junction_length >= 10 &
      d$non_N_nucleotide_prop >= 0.99 &
      !is.na(d$max_gap_length) & d$max_gap_length <= max_gap_ceiling
    ok[is.na(ok)] <- FALSE
    n_spot <- length(unique(d$spatial_id[ok]))

    out[[length(out) + 1L]] <- data.frame(
      chain = if (ch == "bcr") "BCR (IGH)" else "TCR (TRB)",
      platform = cl$platform, sample = cl$sample,
      identity = cl$identity, frequency = cl$consensus_freq,
      n_total = nrow(d), n_quality = sum(ok), n_barcodes = n_spot,
      seqs_per_barcode = if (n_spot > 0) sum(ok) / n_spot else NA_real_,
      reads_per_consensus = if (any(ok)) mean(d$consensus_count[ok], na.rm = TRUE) else NA_real_,
      stringsAsFactors = FALSE
    )

    rm(d)
  }
  message("scored ", ch, ": ", nrow(cells), " cells")
}

res <- bind_rows(out)
# Replicate index makes colour mean the same thing in every facet, since the
# sample names differ between platforms.
res <- res %>%
  mutate(tissue = ifelse(grepl("^tonsil", sample), "Tonsil", "Thymus")) %>%
  group_by(chain, platform) %>%
  mutate(replicate = paste("Replicate", match(sample, sort(unique(sample))))) %>%
  ungroup()

fig_dir <- file.path(sweep_root, "results_figure")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(res, file.path(fig_dir, "sweep_figure_data.csv"), row.names = FALSE)

message("\nrows: ", nrow(res))
print(res %>% count(chain, platform, name = "cells"))
