# Run one array task: one (platform, identity), looping over the frequencies.
#
# `skip_existing = TRUE` does the real work here. The first frequency runs
# ClusterSets, ParseHeaders and AlignSets; every later frequency skips straight
# to BuildConsensus, because the align-pass file already exists. It also makes
# the job restartable.

source(file.path(Sys.getenv("ANALYSIS_ROOT"), "presto_param_sweep/00_config.R"))

devtools::load_all(Sys.getenv("SIRUP_PATH"), quiet = TRUE)

task_id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = NA))
if (is.na(task_id)) stop("SLURM_ARRAY_TASK_ID is not set.")

tasks <- read.csv(file.path(results_dir, "tier1_tasks.csv"), stringsAsFactors = FALSE)
task <- tasks[tasks$task_id == task_id, ]
stopifnot(nrow(task) == 1L)

message("=== task ", task_id, ": ", task$platform, " identity ", task$identity, " ===")
message("input:      ", task$input)
message("cluster on: ", task$cluster_field)
message("output_dir: ", task$output_dir)
stopifnot(file.exists(task$input))

dir.create(task$output_dir, recursive = TRUE, showWarnings = FALSE)

# Which annotations survive the barcode stage. Read the first header rather
# than assume: ../processing_thymus only writes c_call when the input table has
# one, so TRB tonsil molecules carry none.
copy_fields <- NULL
copy_actions <- "majority"
if (arm == "umi_support") {
  first_header <- readLines(task$input, n = 1L)
  copy_fields <- c("CC_BC_UMI", "N_PRODUCTIVE_READS")
  copy_actions <- c("sum", "sum")
  if (grepl("[|]c_call=", first_header, ignore.case = TRUE)) {
    copy_fields <- c(copy_fields, "C_CALL")
    copy_actions <- c(copy_actions, "majority")
  }
  message("copy fields: ", paste(copy_fields, collapse = ", "))
}

for (freq in freq_grid) {
  message("--- consensus_freq ", freq, " (", format(Sys.time()), ") ---")
  t0 <- Sys.time()

  res <- processSpatialSample(
    input               = task$input,
    input_type          = "spatial_fasta",
    output_dir          = task$output_dir,
    receptor            = receptor,
    identity            = task$identity,
    consensus_freq      = freq,
    consensus_min_count = consensus_min_count,
    cluster_field       = task$cluster_field,
    parse_act           = parse_act,
    delimiters          = delimiters,
    consensus_max_error = consensus_max_error,
    consensus_max_gap   = consensus_max_gap,
    germline_glob       = germline_glob,
    igblast_base        = igblast_base,
    muscle_exec         = muscle_exec,
    nproc               = nproc,
    # The umi_support arm sums the molecular support across the barcode stage,
    # exactly as ../processing_thymus does, so the quality filter downstream can
    # use cc_bc_umi rather than a read count. C_CALL is only asked for when the
    # molecule headers actually carry it: BuildConsensus aborts on a --cf field
    # that is absent, and the tonsil TRB input has no constant-region call
    # because its AIRR table has no c_call column.
    consensus_copy_fields = copy_fields,
    consensus_copy_action = copy_actions,
    skip_existing       = TRUE
  )

  message("  db_pass: ", res$db_pass)
  message("  elapsed: ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
}

message("=== task ", task_id, " done ===")
