#!/usr/bin/env bash
# pRESTO consensus and IgBLAST for the public Engblom tonsil table (BCR + TCR), with UMI support.
#   bash processing_tonsil/run.sh
# Needs the first-pass table from preprocessing_rad. This script submits that stage first.
# Use SKIP_PREPROCESS=1 if the table is already in preprocessing_rad/engblom_public/unified/ (see lib/common.sh).
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$ROOT/lib/common.sh"
needs_imgt processing_tonsil
if [[ "$SKIP_PREREQ" != "1" ]]; then needs_tonsil_table processing_tonsil; else need_built processing_tonsil preprocessing_rad/engblom_public/unified/bcr_tcr.tsv.gz; fi
finish_needs

dep=""
if [[ "$SKIP_PREREQ" != "1" && "$SKIP_PREPROCESS" != "1" ]]; then dep="$(child_ids preprocessing_rad/run.sh tonsil)"; fi

# Task 1 is IGH, task 2 is TRB. The jobs peaked at 12 GB.
pn=$(subs pn_process "$dep" --array=1,2 --cpus-per-task=5 --mem=16G --time=01:00:00 --output="logs/pn_process_%A_%a.out" \
  --wrap="cd '$ROOT' && export PATH=\${PRESTO_BIN_DIR:+\$PRESTO_BIN_DIR:}\$PATH OMP_NUM_THREADS=\$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
&& Rscript --vanilla processing_tonsil/01_process_sample.R")
emit_ids "$pn"
