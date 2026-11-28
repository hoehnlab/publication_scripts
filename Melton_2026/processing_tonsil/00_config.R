# Configuration for the processing of the PUBLIC tonsil data (Engblom et al., Zenodo 7961605).
#
# The pipeline and settings are those of ../processing_thymus: UMI support (umi_weight = TRUE,
# consensus_max_gap = 0.51, umi_identity 0.95, min_umi_support 2), BCR at identity 1.0 and TCR at 0.99, and
# barcode + section as the clustering key. Only the input differs.
#
# UPSTREAM (how the input table was made; not part of this folder)
#   Authors' MiXCR alignment export + authors' barcode/UMI table -> tagged FASTA (tagged_fasta.py) ->
#   IgBLAST 1.22.0 (preprocessing_rad/engblom_public/engblom_to_igblast.py) -> bcr_tcr.tsv.gz.
#
# INPUT
#   preprocessing_rad/engblom_public/unified/bcr_tcr.tsv.gz  (one IgBLAST AIRR table, 666,700 rows:
#   554,798 BCR + 111,902 TCR, split by `query_family`). The table carries `spot_barcode` (16 nt) and `umi`
#   (12 nt) from the authors' own tag table; all rows carry both. The file is read directly through pigz.
#
# NOTES ON THE INPUT TABLE
#   1. The columns are `spot_barcode` and `umi`.
#   2. There is no `library` column. The library is inside `source_description` (for example
#      `m64204e_.../ccs-Tonsil_Zstack_1_1T:1B ...` or `m64077_.../ccs-TonsilZ_section12 ...`), and 01_process_sample.R
#      extracts it. The author barcode is NOT unique across libraries (the authors say to keep the library), so the
#      section goes into `barcode_sample`, the clustering key.
#   3. `sequence_id` is already unique per read (TON_LR_a000000001_t0 ...), so de-duplication uses it.
#   4. Eight libraries map to six sections (see `section_map` at the end): the Zstack_1 libraries are section 17 and
#      the Zstack_4 libraries are section 32.

repro_root <- file.path(Sys.getenv("ANALYSIS_ROOT"), "processing_tonsil")
input_table <- file.path(Sys.getenv("ANALYSIS_ROOT"), "preprocessing_rad/engblom_public/unified/bcr_tcr.tsv.gz")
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

# Only the columns the filter, the FASTA writer and de-duplication use.
keep_cols <- c("sequence_id", "sequence_alignment", "locus", "productive",
               "v_sequence_start", "v_sequence_end",
               "j_sequence_start", "j_sequence_end", "junction_length", "c_call",
               "spot_barcode", "umi", "source_description", "query_family")

# --- the two tonsil jobs --------------------------------------------------
tasks <- data.frame(
  task_id   = 1:2,
  dataset   = "tonsil_public",
  chain     = c("bcr", "tcr"),          # also the value of `query_family` to keep
  locus_val = c("IGH", "TRB"),
  receptor  = c("ig", "tr"),
  identity  = c("1.0", "0.99"),
  cluster_field = "barcode_sample",
  min_v_length = c(100, 50),
  min_j_length = 10,
  barcode_suffix = "-1",
  stem = c("public_tonsil_heavy_all_BCRs", "public_tonsil_beta_all_TCRs"),
  germline_glob = file.path(germline_dir, c("imgt_human_*.fasta", "imgt_human_TR*.fasta")),
  align_log_name = c("align_heavy.log", "align_beta.log"),
  consensus_log_name = c("build_consensus_heavy.log", "build_consensus_beta.log"),
  stringsAsFactors = FALSE
)
tasks$new_dir <- file.path(out_root, tasks$dataset, tasks$chain)

# Library -> section, used in `barcode_sample`.
section_map <- c(
  "TonsilZ_section12" = "tonsil_12",
  "TonsilZ_section16" = "tonsil_16",
  "TonsilZ_section21" = "tonsil_21",
  "TonsilZ_section31" = "tonsil_31",
  "Tonsil_Zstack_1_1T" = "tonsil_17",
  "Tonsil_Zstack_1_4T" = "tonsil_17",
  "Tonsil_Zstack_4_1T" = "tonsil_32",
  "Tonsil_Zstack_4_4T" = "tonsil_32"
)
