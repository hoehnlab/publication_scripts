#!/usr/bin/env bash
# pRESTO consensus and IgBLAST for the MG thymus slices KH01 and KH02 (BCR + TCR), with UMI support.
#   bash processing_thymus/run.sh
# Needs the first-pass IgBLAST tables from preprocessing_rad. This script submits that stage first.
# Use SKIP_PREPROCESS=1 if the tables are already in preprocessing_rad/igblast_unified/ (see lib/common.sh).
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$ROOT/lib/common.sh"
needs_imgt processing_thymus
if [[ "$SKIP_PREREQ" != "1" ]]; then needs_thymus_tables processing_thymus; else need_built processing_thymus preprocessing_rad/igblast_unified/kh01/bcr.tsv.gz; fi
finish_needs

dep=""
if [[ "$SKIP_PREREQ" != "1" && "$SKIP_PREPROCESS" != "1" ]]; then dep="$(child_ids preprocessing_rad/run.sh thymus)"; fi

# Decompress the four tables (array 1-4: kh01 bcr, kh02 bcr, kh01 tcr, kh02 tcr).
dec=$(subs pt_decompress "$dep" --array=1-4 --cpus-per-task=4 --mem=4G --time=00:30:00 --output="logs/pt_decompress_%A_%a.out" <<'EOS'
#!/bin/bash
set -euo pipefail
cd "$ANALYSIS_ROOT"
names=(kh01/bcr kh02/bcr kh01/tcr kh02/tcr)
n=${names[$((SLURM_ARRAY_TASK_ID-1))]}
out=processing_thymus/input_tables
mkdir -p "$out"
dest=$out/$(echo "$n" | tr / _).tsv
if command -v pigz >/dev/null; then dec="pigz -dc -p 4"; else dec="gzip -dc"; fi
$dec "preprocessing_rad/igblast_unified/$n.tsv.gz" > "$dest.part"
mv "$dest.part" "$dest"
EOS
)

# One task per table. 40 GB: the thymus tasks ran out of memory at 12 GB.
pt=$(subs pt_process "$dec" --array=1-4 --cpus-per-task=5 --mem=40G --time=01:30:00 --output="logs/pt_process_%A_%a.out" \
  --wrap="cd '$ROOT' && export PATH=\${PRESTO_BIN_DIR:+\$PRESTO_BIN_DIR:}\$PATH OMP_NUM_THREADS=\$SLURM_CPUS_PER_TASK OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
&& Rscript --vanilla processing_thymus/01_process_sample.R")
emit_ids "$pt"
