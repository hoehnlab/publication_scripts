# Configuration for the processing of the MG thymus Visium data (KH01, KH02) with pRESTO and IgBLAST.
#
# INPUT
#   The first-round IgBLAST tables from preprocessing_rad
#   (preprocessing_rad/igblast_unified/{kh01,kh02}/{bcr,tcr}.tsv.gz), one per sample and chain.
#   processing_thymus/run.sh decompresses them into ./input_tables.
#
# METHOD
#   The pipeline runs with `umi_support = TRUE` and `umi_weight = TRUE`. Reads are grouped by barcode AND UMI at
#   identity 0.95 first. Each cluster yields one molecule consensus that carries `cc_bc_umi` (its reads) and
#   `n_productive_reads`. Each molecule consensus enters the barcode-stage consensus once per productive read, so a
#   short read from one molecule cannot trim the consensus of many full-length reads. `consensus_count` counts
#   reads. The barcode step keeps a consensus when the summed `cc_bc_umi` reaches `min_umi_support`.
#   `consensus_max_gap` is 0.51: a position is kept when at least half of the reads cover it.
#
#   The V/J length thresholds are 100 for IGH, 50 for TRB and 10 for J. They are passed to filterAirr(), which
#   measures `end - start + 1`.
#
# FORMAT OF THE INPUT TABLES
#   1. The spatial barcode is a column. The tables carry `cell_barcode` (16 nt), `umi` (12 nt) and
#      `rad_CB`/`rad_UB`. The read ID is a plain query index (`KH01__110ng__pass:query000000000001`). The
#      barcode is read from `cell_barcode`, and no regex is involved.
#   2. `original_header` contains raw tabs (the SAM tags `CB:Z:... CR:Z:... UB:Z:... TS:A:+`) inside a quoted
#      field. Splitting on tabs gives 134 fields instead of 130 and shifts every column after it. Read the files
#      with fread(), which handles the quoting and returns the 130 columns.
#   3. De-duplication keys on `original_read_id` + barcode rather than the read ID, because the read ID is a
#      per-row query index and never collides.

repro_root <- file.path(Sys.getenv("ANALYSIS_ROOT"), "processing_thymus")
rad_dir    <- file.path(repro_root, "input_tables")   # decompressed copies of the first-round IgBLAST tables
out_root   <- file.path(repro_root, "output")

# --- pRESTO settings ------------------------------------------------------
# Clustering identity is set per chain (see the `identity` column in the tasks
# table below): BCR (IGH) at 1.0 and TCR (TRB) at 0.99. Standard Visium spots
# are 55 um and hold many cells, so for the BCR two reads differing by one base
# may be clonally related sequences from different cells and must not be merged;
# it is kept at full identity. The TCR is clustered at 0.99, the setting used to
# process the TCRs. The base-frequency threshold is the recommendation from
# ../presto_param_sweep and is the same for both chains.
#
# The threshold is close to inert at identity 1.0, but not entirely. The sweep
# measured the same quality-sequence yield at every frequency from 0.51 to 0.9
# for all eight Visium samples and both chains
# (`results/final_settings_scores.csv`), because that metric is a filtered count
# and cannot see a changed base. vsearch still groups reads that agree over their
# overlap but differ in length, so some positions carry competing bases, and the
# threshold decides whether they are called or masked as N. Changing an N changes
# the IgBLAST alignment downstream, which is why v_call, junction and the cigars
# move for a handful of rows.
# Strings, so the file names read `ident_1.0` / `ident_0.99` and `freq_0.51`.
# Identity is per task (see the `identity` column below), not global.
consensus_freq      <- "0.51"
consensus_min_count <- 2
consensus_max_error <- 0.1
consensus_max_gap   <- 0.51
min_junction_length <- 1

# Carry the first IgBLAST's constant-region call across the consensus step, the
# consensus step. See the section above.
consensus_copy_fields <- "C_CALL"
consensus_copy_action <- "majority"

# --- UMI support ----------------------------------------------------------
# processSpatialSample() prepends CC_BC_UMI and N_PRODUCTIVE_READS to the copy
# fields and sums them, runs the barcode step at `-n 1`, and applies the floor
# below after MakeDb, writing a filtered copy beside db_pass.
umi_support     <- TRUE
umi_weight      <- TRUE   # one vote per read in the barcode consensus (see header)
umi_field       <- "umi"
umi_identity    <- 0.95
min_umi_support <- 2

# Header/parse settings follow the function's own convention: the
# spatial FASTA it writes uses `=` between field and value, and "set" keeps a
# separator when ParseHeaders merges the barcode and cluster fields ("cat" glues
# them together).
delimiters <- c("|", "=", ",")
parse_act  <- "set"

igblast_base <- Sys.getenv("IGBLAST_DIR", "~/software/igblast")
muscle_exec  <- Sys.getenv("MUSCLE_EXEC", "~/software/muscle3.8.31_i86linux64")
nproc <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "10"))  # follows the partition

germline_dir <- file.path(Sys.getenv("ANALYSIS_ROOT"), "raw_data/imgt_germlines/human/vdj")

# Only the columns the filter, the FASTA writer and de-duplication use. The
# decompressed inputs are 13-25 GB across 130 columns, and no other column can
# change which rows pass or what the FASTA holds.
keep_cols <- c("sequence_id", "sequence_alignment", "locus", "productive",
               "v_sequence_start", "v_sequence_end",
               "j_sequence_start", "j_sequence_end", "junction_length", "c_call",
               "cell_barcode", "original_read_id", "umi", "library")

# --- the four thymus jobs -------------------------------------------------
tasks <- data.frame(
  # BCR first, then TCR.
  task_id   = 1:4,
  dataset   = c("kh01", "kh02", "kh01", "kh02"),
  chain     = c("bcr", "bcr", "tcr", "tcr"),
  style     = rep("thymus", 4),   # barcode and UMI are columns of the table
  locus_val = c("IGH", "IGH", "TRB", "TRB"),
  receptor  = c("ig", "ig", "tr", "tr"),
  identity  = c("1.0", "1.0", "0.99", "0.99"),
  cluster_field = rep("barcode", 4),
  # Plain thresholds, passed straight to filterAirr(). No +1 here.
  min_v_length = c(100, 100, 50, 50),
  min_j_length = rep(10, 4),
  barcode_regex  = rep("", 4),   # unused: the tables have barcode, UMI and library as columns
  barcode_suffix = rep("", 4),
  umi_regex      = rep("", 4),
  input = file.path(rad_dir, c("kh01_bcr.tsv", "kh02_bcr.tsv", "kh01_tcr.tsv", "kh02_tcr.tsv")),
  stem = c("filtered_igh", "filtered_igh", "filtered_trb", "filtered_trb"),
  germline_glob = file.path(germline_dir,
                            c("imgt_human_IG*.fasta", "imgt_human_IG*.fasta",
                              "imgt_human_TR*.fasta", "imgt_human_TR*.fasta")),
  align_log_name = c("align_igh.log", "align_igh.log", "align_trb.log", "align_trb.log"),
  consensus_log_name = c("build_consensus_igh.log", "build_consensus_igh.log",
                         "build_consensus_trb.log", "build_consensus_trb.log"),
  stringsAsFactors = FALSE
)

tasks$new_dir <- file.path(out_root, tasks$dataset, tasks$chain)
