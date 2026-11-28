# Build the umi_support arm's inputs: thymus from ../processing_thymus, tonsil from
# ../processing_tonsil (public Engblom data).
#
# The arm sweeps only the barcode stage, so its inputs are the molecule
# consensus sequences processSpatialSample(umi_support = TRUE) already wrote:
# one record per barcode-UMI cluster, carrying cc_bc_umi and n_productive_reads.
#
# The thymus FASTAs are copied as they are. The tonsil FASTA holds all six
# sections, so it is split by section. Splitting is lossless: the UMI stage
# grouped on barcode_sample + UMI, and barcode_sample carries the section, so
# no cluster ever spanned two sections. Splitting afterwards gives exactly what
# running the sections separately would have given, and lets the supplementary
# figure keep one line per biological replicate.

Sys.setenv(SIRUP_SWEEP_ARM = "umi_support")
chain <- Sys.getenv("SIRUP_SWEEP_CHAIN", "bcr")
source(file.path(Sys.getenv("ANALYSIS_ROOT"), "presto_param_sweep/00_config.R"))

suppressPackageStartupMessages(library(stringr))

# Thymus: the output of ../processing_thymus. Tonsil: the public Engblom data processed in ../processing_tonsil.
thymus_out <- file.path(Sys.getenv("ANALYSIS_ROOT"), "processing_thymus/output")
tonsil_out <- file.path(Sys.getenv("ANALYSIS_ROOT"), "processing_tonsil/output")
chain_dir <- if (chain == "bcr") "bcr" else "tcr"
dest_dir <- file.path(work_root, "inputs")
dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)

read_fasta <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- lines[nzchar(lines)]
  is_h <- startsWith(lines, ">")
  ids <- sub("^>", "", lines[is_h])
  grp <- cumsum(is_h)
  seqs <- vapply(split(lines[!is_h], grp[!is_h]), paste, character(1), collapse = "")
  data.frame(id = ids, seq = unname(seqs[as.character(seq_along(ids))]),
             stringsAsFactors = FALSE)
}
write_fasta <- function(df, path) {
  writeLines(as.vector(rbind(paste0(">", df$id), df$seq)), path)
}
one_input <- function(ds) {
  umi_out <- if (ds == "tonsil_public") tonsil_out else thymus_out
  f <- list.files(file.path(umi_out, ds, chain_dir), pattern = "_spatial\\.fasta$", full.names = TRUE)
  stopifnot(length(f) == 1L)
  f
}

# --- thymus: copy ---------------------------------------------------------
for (ds in c("kh01", "kh02")) {
  dest <- file.path(dest_dir, sprintf("visium_%s_%s_umisup.fasta", ds, chain))
  file.copy(one_input(ds), dest, overwrite = TRUE)
  message(ds, ": ", length(grep("^>", readLines(dest, warn = FALSE))), " molecules -> ", basename(dest))
}

# --- tonsil: split by section --------------------------------------------
fa <- read_fasta(one_input("tonsil_public"))
section <- str_match(fa$id, "barcode_sample=[^|]*_(tonsil_[0-9]+)")[, 2]
if (anyNA(section)) stop(sum(is.na(section)), " tonsil records have no section in barcode_sample.")
for (sec in tonsil_sections) {
  part <- fa[section == sec, , drop = FALSE]
  dest <- file.path(dest_dir, sprintf("%s_%s_umisup.fasta", sec, chain))
  write_fasta(part, dest)
  message(sec, ": ", nrow(part), " molecules -> ", basename(dest))
}
stopifnot(setequal(unique(section), tonsil_sections))
message("total tonsil molecules split: ", nrow(fa))
