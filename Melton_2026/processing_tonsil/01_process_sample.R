# Process one chain (BCR heavy or TCR beta) of the PUBLIC tonsil table (Zenodo 7961605) with UMI support.
# Driven by SLURM_ARRAY_TASK_ID over the `tasks` table in 00_config.R. Same call and settings as
# ../processing_thymus; only the input handling differs (see 00_config.R).
# The first IgBLAST is not run here. The input table was made upstream (preprocessing_rad, engblom_to_igblast.py):
# the authors' MiXCR target sequences were tagged with the authors' barcode and UMI, then annotated with
# IgBLAST 1.22.0. It is not an annotation table from the data providers.

source(file.path(Sys.getenv("ANALYSIS_ROOT"), "processing_tonsil/00_config.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})
devtools::load_all(Sys.getenv("SIRUP_PATH"), quiet = TRUE)

# Reading the input is the slow stage: 20-32 GB across 130 columns, and fread
# managed only ~26k rows/s pinned to one thread. Use every allocated core.
setDTthreads(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = nproc)))

task_id <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", unset = NA))
if (is.na(task_id)) stop("SLURM_ARRAY_TASK_ID is not set.")
s <- tasks[tasks$task_id == task_id, ]
stopifnot(nrow(s) == 1L)

message("=== task ", task_id, ": ", s$dataset, " ", s$chain,
        " (", s$locus_val, ") ===")
message("identity: ", s$identity, " | consensus freq: ", consensus_freq,
        " | min consensus count: ", consensus_min_count)
message("SIRUP loaded from source | data.table threads: ", getDTthreads())
message("umi_support: ", umi_support, " | umi_weight: ", umi_weight, " | max gap: ", consensus_max_gap,
        " | umi_identity: ", umi_identity,
        " | min_umi_support: ", min_umi_support)
message("input:   ", input_table)
message("new dir: ", s$new_dir)
stopifnot(file.exists(input_table))
dir.create(s$new_dir, recursive = TRUE, showWarnings = FALSE)

t0 <- Sys.time()

# --- 1. read the columns the filter and the FASTA writer need -------------
message("Reading selected columns ...")
pig <- paste("pigz -dc -p", getDTthreads(), shQuote(input_table))
have <- names(fread(cmd = pig, nrows = 0))
missing <- setdiff(keep_cols, have)
if (length(missing) > 0) stop("columns absent from the input: ", paste(missing, collapse = ", "))
int_cols <- c("v_sequence_start", "v_sequence_end", "j_sequence_start", "j_sequence_end", "junction_length")
airr <- fread(cmd = pig, select = keep_cols,
              colClasses = list(character = setdiff(keep_cols, int_cols), integer = int_cols),
              showProgress = FALSE)
message("  rows in the whole table: ", nrow(airr))
airr <- airr[airr$query_family == s$chain, ]
message("  rows with query_family == ", s$chain, ": ", nrow(airr))

# This table lists tied constant-region calls, comma separated (for example "IGHG1*04,IGHG1*10"). A comma is a
# pRESTO header delimiter, so keep the first call of each list.
n_multi <- sum(grepl(",", airr$c_call, fixed = TRUE))
airr$c_call <- sub(",.*$", "", airr$c_call)
message("  c_call lists shortened to their first call: ", n_multi)

# --- 2. spatial barcode, UMI and section ---------------------------------
# `spot_barcode` (16 nt) and `umi` (12 nt) are the authors' own tags. The barcode is not unique across libraries,
# so the section goes into `barcode_sample`, the clustering key. The library sits in
# `source_description`: "<movie>/<zmw>/ccs-<library>[: or space]...".
airr$library <- sub("[: ].*$", "", sub("^.*?ccs-", "", airr$source_description, perl = TRUE))
unknown <- setdiff(unique(airr$library), names(section_map))
if (length(unknown) > 0) stop("Libraries absent from section_map: ", paste(unknown, collapse = ", "))
airr$sample_id <- unname(section_map[airr$library])
airr$barcode <- ifelse(is.na(airr$spot_barcode) | airr$spot_barcode == "", NA_character_,
                       paste0(airr$spot_barcode, s$barcode_suffix))
airr$barcode_sample <- ifelse(is.na(airr$barcode), NA_character_, paste0(airr$barcode, "_", airr$sample_id))
message("  sections found: ", paste(sort(unique(airr$sample_id)), collapse = ", "))
message("  reads per section:"); print(table(airr$sample_id))

key <- as.character(airr[[s$cluster_field]])
n_bad <- sum(is.na(key) | key == "")
message("  clustering key missing in ", n_bad, " of ", nrow(airr), " rows (",
        round(100 * n_bad / max(nrow(airr), 1), 2), "%)")
if (n_bad == nrow(airr)) stop("`", s$cluster_field, "` is empty for every row.")
airr <- airr[!is.na(key) & key != "", ]

n_no_umi <- sum(is.na(airr$umi) | airr$umi == "")
message("  reads with a UMI: ", nrow(airr) - n_no_umi, " of ", nrow(airr))

if (any(grepl("[|=,]", airr[[s$cluster_field]]))) {
  stop("`", s$cluster_field, "` contains a pRESTO delimiter.")
}

airr <- airr[!is.na(airr$sequence_alignment) & airr$sequence_alignment != "", ]
message("  rows with an alignment: ", nrow(airr))

# --- 4. drop duplicate reads --------------------------------------------
# `sequence_id` is already unique per read in this table.
read_key <- as.character(airr$sequence_id)
dup_key <- paste(read_key, airr[[s$cluster_field]], sep = "\r")
n_dup <- sum(duplicated(dup_key))
if (n_dup > 0) {
  message("  duplicate read/barcode pairs: ", n_dup, " (keeping the longest alignment of each)")
  ord <- order(dup_key, -nchar(gsub("[.-]", "", airr$sequence_alignment)))
  airr <- airr[ord, ]
  read_key <- read_key[ord]
  airr <- airr[!duplicated(paste(read_key, airr[[s$cluster_field]], sep = "\r")), ]
  message("  rows after de-duplication: ", nrow(airr))
}

# --- 5. FASTA header, carrying the constant-region call -------------------
# filterAirr() would write "sequence_id=<id>|<field>=<value>" and nothing else,
# so the header is built here with a third field. BuildConsensus.py then votes
# on it via `--cf C_CALL --act majority`, and because the delimiter is `=`,
# MakeDb.py parses the result into the AIRR `c_call` column with its agreement
# in `c_call_freq`. MakeDb also fills `c_call` from the IgBLAST parse, but that
# is always empty here, so the vote replaces it.
# Reads with no call carry "NA", so a group where most
# reads have no constant region ends up with no call.
has_c_call <- "c_call" %in% names(airr)
if (has_c_call) {
  c_call_for_header <- ifelse(
    is.na(airr$c_call) | airr$c_call == "", "NA", airr$c_call
  )
  airr$spatial_sequence_id <- paste0(
    "sequence_id=", airr$sequence_id,
    "|", s$cluster_field, "=", airr[[s$cluster_field]],
    "|c_call=", c_call_for_header
  )
  message("  reads with a constant-region call: ", sum(c_call_for_header != "NA"),
          " of ", nrow(airr))
} else {
  # TCR: no c_call column in the input, so no field and no --cf.
  airr$spatial_sequence_id <- paste0(
    "sequence_id=", airr$sequence_id,
    "|", s$cluster_field, "=", airr[[s$cluster_field]]
  )
  message("  no c_call column in the input; header carries no c_call field.")
}
message("  header example: ", airr$spatial_sequence_id[[1L]])

# --- 6. the pipeline -----------------------------------------------------
# Plain thresholds: filterAirr() measures end - start + 1 and gets 100/50 and 10
# directly.
res <- processSpatialSample(
  input = as.data.frame(airr),
  input_type = "airr",
  output_dir = s$new_dir,
  sample_name = s$stem,
  receptor = s$receptor,
  identity = s$identity,
  consensus_freq = consensus_freq,
  cluster_field = s$cluster_field,
  parse_act = parse_act,
  delimiters = delimiters,
  germline_glob = s$germline_glob,
  igblast_base = igblast_base,
  muscle_exec = muscle_exec,
  nproc = nproc,
  # Rows with an unresolved barcode are already gone, so this is a backstop.
  invalid_spatial_ids = "drop",
  consensus_min_count = consensus_min_count,
  umi_support = umi_support,
  umi_weight = umi_weight,
  umi_field = umi_field,
  umi_identity = umi_identity,
  min_umi_support = min_umi_support,
  consensus_copy_fields = if (has_c_call) consensus_copy_fields else NULL,
  consensus_copy_action = consensus_copy_action,
  consensus_max_error = consensus_max_error,
  consensus_max_gap = consensus_max_gap,
  # FALSE on purpose: the output names do not change when a setting like
  # `--cf` does, so skipping existing files would silently keep a stale run.
  skip_existing = FALSE,
  filter_args = list(
    locus_val = s$locus_val,
    min_v_length = s$min_v_length,
    min_j_length = s$min_j_length,
    min_junction_length = min_junction_length,
    productive_only = FALSE,     # productivity is judged after the consensus
    complete_vdj = FALSE,
    min_consensus_count = NULL,  # no consensus_count exists yet
    spatial_id = s$cluster_field,
    # The header column above is ours; filterAirr() must not overwrite it.
    add_spatial_sequence_id = FALSE
  ),
  align_log = file.path(s$new_dir, s$align_log_name),
  consensus_log = file.path(s$new_dir, s$consensus_log_name)
)

message("\n=== done in ", round(difftime(Sys.time(), t0, units = "mins"), 1), " min ===")
message("raw rows kept:   ", res$n_raw)
message("after filter:    ", res$n_filtered)
message("spatial FASTA:   ", res$spatial_fasta)
message("consensus FASTA: ", res$consensus)
message("db_pass:         ", res$db_pass)
message("db_pass (support >= ", min_umi_support, "): ", res$db_pass_umi)
