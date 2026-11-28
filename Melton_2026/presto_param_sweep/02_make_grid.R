# Build the tier-1 grid and assert the output paths cannot collide.
#
# One array task per (platform, identity). Each task loops over every frequency,
# reusing the single clustering and alignment pass for that identity.

source(file.path(Sys.getenv("ANALYSIS_ROOT"), "presto_param_sweep/00_config.R"))

devtools::load_all(Sys.getenv("SIRUP_PATH"), quiet = TRUE)

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

# One row per array task.
tasks <- merge(platforms, data.frame(identity = identity_grid), by = NULL)
tasks <- tasks[order(tasks$platform, tasks$sample, tasks$identity), ]
tasks$task_id <- seq_len(nrow(tasks))
# All frequencies for one identity share an output dir, so they share the
# cluster-pass and align-pass files.
tasks$output_dir <- file.path(work_root, tasks$platform, tasks$sample,
                              sprintf("ident_%s", tasks$identity))

write.csv(tasks, file.path(results_dir, "tier1_tasks.csv"), row.names = FALSE)
message("Wrote ", nrow(tasks), " array tasks (",
        nrow(platforms), " platform-samples x ", length(identity_grid), " identities).")

# One row per pRESTO cell, for the scoring step.
cells <- merge(tasks, data.frame(consensus_freq = freq_grid), by = NULL)
cells <- cells[order(cells$platform, cells$sample, cells$identity, cells$consensus_freq), ]
paths <- Map(
  function(input, identity, freq, out_dir, cf) {
    SIRUP:::.presto_paths(input, identity, freq, out_dir,
                          cluster_field = cf,
                          consensus_min_count = consensus_min_count)
  },
  cells$input, cells$identity, cells$consensus_freq, cells$output_dir, cells$cluster_field
)
cells$db_pass  <- vapply(paths, function(p) p$db_pass, character(1))
cells$tag      <- cell_tag(cells$platform, cells$sample, cells$identity, cells$consensus_freq)
cells$aligned  <- vapply(paths, function(p) p$aligned, character(1))

write.csv(cells, file.path(results_dir, "tier1_cells.csv"), row.names = FALSE)

# --- Path collision assertions (check V6) ---------------------------------
# Per-cell outputs must be unique. The cluster/reheader/align files are shared
# on purpose across the frequencies of one identity, so they are checked per
# (platform, identity) instead.
stopifnot(!anyDuplicated(cells$db_pass))
stopifnot(!anyDuplicated(vapply(paths, function(p) p$consensus, character(1))))
stopifnot(!anyDuplicated(vapply(paths, function(p) p$igblast_tsv, character(1))))

prefix_key <- paste(cells$platform, cells$sample, cells$identity)
aligned_per_prefix <- tapply(cells$aligned, prefix_key, function(x) length(unique(x)))
stopifnot(all(aligned_per_prefix == 1L))
stopifnot(length(unique(cells$aligned)) == nrow(tasks))

message("Wrote ", nrow(cells), " pRESTO cells; ", length(unique(cells$aligned)),
        " shared alignment passes. Path assertions passed.")

for (d in unique(cells$output_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
