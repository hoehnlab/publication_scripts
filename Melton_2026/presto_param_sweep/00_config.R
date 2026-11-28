# Configuration for the pRESTO parameter sweep.
# Sourced by every other script in this directory. All paths are relative to ANALYSIS_ROOT.
#
# The inputs are the molecule consensus FASTAs of ../processing_thymus (thymus: KH01, KH02) and
# ../processing_tonsil (tonsil: the public Engblom data, six sections). Genes are assigned with
# airrblast::assignGenes() and addGaps() inside processSpatialSample().
# The UMI stage of the pipeline is not swept: it keeps the settings of ../processing_thymus (identity 0.95,
# frequency 0.51). The sweep covers the barcode stage that follows it. Each molecule is written once per
# productive read (umi_weight = TRUE), and consensus_max_gap is 0.51.

sweep_root <- file.path(Sys.getenv("ANALYSIS_ROOT"), "presto_param_sweep")

# Which receptor chain to sweep. Set SIRUP_SWEEP_CHAIN=trb for the TRB sweep.
# The BCR run keeps `work/` and `results/`; TRB uses its own directories so the
# finished BCR results are never touched.
chain <- Sys.getenv("SIRUP_SWEEP_CHAIN", "bcr")
if (!chain %in% c("bcr", "trb")) stop("SIRUP_SWEEP_CHAIN must be bcr or trb.")

# Clustering arm. "barcode" is the main sweep: reads are grouped by spatial
# barcode, so a consensus is a per-spot consensus and `consensus_count` is a
# read count. "umi" groups by barcode AND UMI instead, so each consensus is one
# original molecule and `consensus_count` counts reads of that molecule.
#
# The UMI arm covers the thymus Visium samples only, because they are the only
# ones with usable UMIs in both chains: the tonsil UMIs sit inside the PacBio
# read name. Clustering is on the composite barcode+UMI rather than the UMI
# alone, since the same UMI can occur under different barcodes and grouping on
# it alone would merge molecules across cells.
# "umi_support" is a third arm. It sweeps the SECOND
# consensus stage of the pipeline that ../processing_thymus runs: the barcode-UMI
# molecule consensus sequences that processSpatialSample(umi_support = TRUE)
# wrote are taken as given, and only the barcode-stage identity and consensus
# frequency vary. The UMI stage itself is NOT swept here; it keeps the settings
# ../processing_thymus used (identity 0.95, frequency 0.51).
arm <- Sys.getenv("SIRUP_SWEEP_ARM", "umi_support")
if (!arm %in% c("barcode", "umi", "umi_support")) {
  stop("SIRUP_SWEEP_ARM must be barcode, umi or umi_support.")
}
# Heavy pRESTO intermediates (~39 GB) live under the sweep directory so the
# scripts, the results and the artifacts they came from stay together.
work_root  <- file.path(sweep_root, paste0(
  if (chain == "bcr") "work" else paste0("work_", chain),
  switch(arm, barcode = "", umi = "_umi", umi_support = "_umisup")
))
results_dir <- file.path(sweep_root, paste0(
  if (chain == "bcr") "results" else paste0("results_", chain),
  switch(arm, barcode = "", umi = "_umi", umi_support = "_umisup")
))

germline_glob <- sprintf(
  file.path(Sys.getenv("ANALYSIS_ROOT"), "raw_data/imgt_germlines/human/vdj/imgt_human_%s*.fasta"),
  if (chain == "bcr") "IG" else "TR"
)
igblast_base  <- Sys.getenv("IGBLAST_DIR", "~/software/igblast")
muscle_exec   <- Sys.getenv("MUSCLE_EXEC", "~/software/muscle3.8.31_i86linux64")

nproc <- 5

# --- Platforms -------------------------------------------------------------
# `input` is the pRESTO-ready spatial FASTA produced after the initial igblast
# run and the first filtering step. `cluster_field` is the FASTA header field
# that reads are clustered within.
# `barcode_regex` is asserted against the recovered spatial ID (check V2).

# The six engblom tonsil tissue sections are standard Visium, so they join
# KH01 and KH02 as Visium replicates -- eight in total. Each section is its own
# sample with its own input FASTA, so `cluster_field` is plain "barcode", making
# them exact structural peers of the thymus samples. Splitting rather than
# pooling matters because clustering happens within a spatial barcode: reads
# from two sections sharing a 16 nt spot barcode must never merge.
tonsil_sections <- c("tonsil_12", "tonsil_16", "tonsil_17",
                     "tonsil_21", "tonsil_31", "tonsil_32")

platforms <- data.frame(
  platform = rep("visium", 2 + length(tonsil_sections)),
  sample = c("KH01", "KH02", tonsil_sections),
  input = c(
    file.path(work_root, "inputs", if (chain == "bcr") "visium_kh01_igh.fasta" else "visium_kh01_trb.fasta"),
    file.path(work_root, "inputs", if (chain == "bcr") "visium_kh02_igh.fasta" else "visium_kh02_trb.fasta"),
    file.path(work_root, "inputs", sprintf("%s_%s.fasta", tonsil_sections, chain))
  ),
  cluster_field = rep("barcode", 2 + length(tonsil_sections)),
  barcode_regex = NA_character_,
  stringsAsFactors = FALSE
)

if (arm == "umi") {
  platforms$cluster_field <- "barcode_umi"
  platforms$input <- file.path(work_root, "inputs",
                               sprintf("%s_%s_umi.fasta", tolower(platforms$sample), chain))
  rownames(platforms) <- NULL
}

if (arm == "umi_support") {
  # The inputs are the molecule consensus sequences ../processing_thymus already
  # wrote, one record per barcode-UMI cluster, with cc_bc_umi and
  # n_productive_reads in the header. Taking them as given means the UMI stage
  # is not recomputed once per identity, and the sweep covers exactly the
  # barcode stage that follows it. 01f_prep_umisup_inputs.R stages them here.
  #
  # The tonsil is split back into its six sections, so the figure keeps one
  # line per biological replicate. The split is lossless: the UMI stage grouped
  # on barcode_sample + UMI, and barcode_sample carries the section, so no
  # cluster ever spanned two sections.
  #
  platforms <- data.frame(
    platform = "visium",
    sample   = c("KH01", "KH02", tonsil_sections),
    input    = file.path(work_root, "inputs", c(
      sprintf("visium_kh01_%s_umisup.fasta", chain),
      sprintf("visium_kh02_%s_umisup.fasta", chain),
      sprintf("%s_%s_umisup.fasta", tonsil_sections, chain))),
    # Thymus molecules are keyed on the spot barcode; tonsil molecules keep
    # barcode_sample, which is what ../processing_thymus clustered them on.
    cluster_field = c("barcode", "barcode", rep("barcode_sample", length(tonsil_sections))),
    # Asserted against the spatial ID 04_score_tier2.R recovers from the merged
    # header. The thymus key is a bare 16 nt barcode; the tonsil key carries the
    # "-1" suffix and the section, because that is what it clusters on.
    barcode_regex = c("^[ACGT]{16}$", "^[ACGT]{16}$",
                      rep("^[ACGT]{16}-1_tonsil_[0-9]+$", length(tonsil_sections))),
    stringsAsFactors = FALSE
  )
  rownames(platforms) <- NULL
}

# Cell tag used for per-sequence metric filenames and joins.
cell_tag <- function(platform, sample, identity, freq) {
  sprintf("%s_%s_ident_%s_freq_%s", platform, sample, identity, freq)
}

# --- Tier 1: the expensive pRESTO grid ------------------------------------
# ClusterSets -> ParseHeaders -> AlignSets depend only on `identity`, so one
# array task per (platform, identity) runs that prefix once and then loops the
# frequencies. That is 18 alignment passes instead of 90.
identity_grid <- c(0.8, 0.85, 0.9, 0.925, 0.95, 0.975, 0.99, 1.0)
freq_grid     <- c(0.51, 0.6, 0.7, 0.8, 0.9)

# Held fixed. `consensus_min_count = 1` because BuildConsensus -n gates which
# groups are emitted, not the consensus of a group that passes, so any higher
# minimum is recoverable afterwards from `consensus_count`.
consensus_min_count <- 1
parse_act           <- "set"          # "cat" glues the IDs with no separator
delimiters          <- c("|", "=", ",")
consensus_max_error <- 0.1
consensus_max_gap   <- 0.51
# First-filter thresholds for building sweep inputs (01_prep, 01b, 01c).
# Deliberately permissive: they only drop junk before clustering.
min_v_length_prep        <- 100
min_j_length_prep        <- 10
min_junction_length_prep <- 1

fasta_sequence_col  <- "sequence_alignment"  # matches processSpatialSample default
receptor            <- if (chain == "bcr") "ig" else "tr"
locus_val           <- if (chain == "bcr") "IGH" else "TRB"

# --- Tier 2: the cheap post-consensus grid -------------------------------
# Convenience only. 04_score_tier2.R also writes every per-sequence metric so
# any definition of "quality" can be applied afterwards without re-running.
length_tiers <- list(
  permissive = c(v = 100, j = 10, junction = 1),   # historical Visium
  moderate   = c(v = 200, j = 20, junction = 6),
  strict     = c(v = 250, j = 30, junction = 10)
)
min_consensus_count_grid <- c(1, 2, 3)
max_opening_gap_grid     <- c(Inf, 20, 2)
max_gap_length_grid      <- c(Inf, 12)

# Gap ceiling for the quality definition. This must be locus-specific because
# `max_gap_length` is measured on the IMGT-numbered alignment, and IMGT pads
# IGHV and TRBV by different amounts:
#   IGH: pads at 6/9/12  -> ceiling 15
#   TRB: pads at 18/21   -> ceiling 24
# In both cases the value is the largest padding run plus one codon, which sits
# above the numbering artefact and below real coverage dropouts. Using the IGH
# value of 15 for TRB rejects 100% of TRB sequences.
max_gap_ceiling <- if (chain == "bcr") 15 else 24

# --- Recommended settings ----------------------------
# Quality sequence: IGH, productive, consensus_count >= 2, v_length >= 250,
# j_length >= 30, junction_length >= 10, non_N_nucleotide_prop >= 0.99,
# max_gap_length <= 15.
#
#   platform    identity  consensus_freq  consensus_min_count  collapse_per_barcode
#   visium      1.0       0.51 (inert)    2                    no  (55 um = many cells)
#
# Visium is pinned at identity 1.0 on principle: a 55 um spot holds many cells,
# so reads that differ by a base may be distinct clonally related sequences and
# must not be merged.
recommended <- data.frame(
  platform = "visium",
  identity = 1.0,
  consensus_freq = 0.51,
  consensus_min_count = 2,
  collapse_per_barcode = FALSE,
  stringsAsFactors = FALSE
)
