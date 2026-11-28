#!/usr/bin/env bash
# Shared helpers for the run.sh scripts. Source this file. Do not run it.
# Needs bash 4 or later (associative arrays). The caller must set ROOT first.
#
# Environment variables that every run.sh understands:
#   DRY_RUN=1          Print every job and its dependencies. Submit nothing.
#   SKIP_PREREQ=1      Do not submit the upstream steps that this run.sh needs from other folders.
#                      Use it when those steps are already built.
#   SKIP_PREPROCESS=1  Do not submit the raw-read stage (preprocessing_rad). The first-pass IgBLAST tables must
#                      already be in preprocessing_rad/ (see RAW_DATA_LAYOUT.md).
#   RUN_TYCHE=1        Only fig_5_mg/run.sh. Also submit the TyCHE analysis (BEAST, up to 21 days). Off by default.
#   FORCE=1            Submit every step again, even when it already finished or is already in the queue.

set -euo pipefail
cd "$ROOT"
source "$ROOT/config.sh"

DRY_RUN="${DRY_RUN:-0}"
FORCE="${FORCE:-0}"
SKIP_PREREQ="${SKIP_PREREQ:-0}"
SKIP_PREPROCESS="${SKIP_PREPROCESS:-0}"
RUNNER_MODE="${RUNNER_MODE:-}"
export DRY_RUN FORCE SKIP_PREREQ SKIP_PREPROCESS

SBATCH_COMMON=""
[[ -n "${SLURM_ACCOUNT:-}" ]] && SBATCH_COMMON+=" --account=${SLURM_ACCOUNT}"
[[ -n "${SLURM_PARTITION:-}" ]] && SBATCH_COMMON+=" --partition=${SLURM_PARTITION}"
SBATCH_COMMON+=" ${SBATCH_EXTRA:-}"

mkdir -p logs .done
[[ -f logs/.dry_counter ]] || echo 0 > logs/.dry_counter
if [[ "$DRY_RUN" == "1" && -z "$RUNNER_MODE" ]]; then echo 0 > logs/.dry_counter; fi

# ---- resource requests ("CPUS MEM TIME"), one row per job name --------------------------------
# Source: sacct (MaxRSS, Elapsed) of the original runs on an HPC cluster.
#   memory = 1.3 x peak MaxRSS, rounded up.   time = 2 x longest run, minimum 30 min.
# Exceptions, kept at the request that is known to work (MaxRSS of forking steps is
# inflated by shared memory and cannot be used): f4_01_clones, f4_06_*, f4_07_trees,
# f2_03_deg, f5_s05_comp, processing_thymus (40G).
# Rows with no measurement (preprocess, sweep prep and plot, TyCHE export, Supp 7, Figure 3) are estimates.
declare -A RES=(
  # preprocess
  [pre_thy_inv]="2 4G 00:30:00"     [pre_thy_rad]="1 4G 7-00:00:00"
  [pre_ref]="4 16G 02:00:00"        [pre_init]="2 8G 01:00:00"
  [pre_prep]="4 16G 04:00:00"       [pre_merge]="2 8G 06:00:00"
  [pre_engblom]="4 16G 08:00:00"
  # sweep
  [sweep_01_prep]="2 8G 00:30:00"   [sweep_02_grid]="2 8G 00:30:00"
  [sweep_14_pub]="2 8G 00:30:00"
  # Figure 2
  [f2_00_orig]="4 16G 00:30:00"     [f2_00_add]="4 12G 00:30:00"
  [f2_01_objects]="4 24G 01:00:00"  [f2_02_ingest]="4 16G 00:30:00"
  [f2_02_refin]="4 32G 01:00:00"
  [f2_02_in]="2 8G 00:30:00"
  [f2_03_deg]="8 72G 01:00:00"      [f2_04_prop]="2 8G 00:30:00"
  [f2_04_perm]="2 4G 00:30:00"      [f2_04_poly]="2 16G 00:30:00"
  [f2_05_xcor]="4 24G 00:30:00"     [f2_05_test]="2 4G 00:30:00"     [f2_s04_sec]="4 8G 00:30:00"
  [f2_s04_spa]="4 8G 00:30:00"      [f2_fig2]="4 12G 00:30:00"  [f2_t1_gsea]="2 4G 00:30:00"
  [f2_supp1]="2 8G 00:30:00"        [f2_supp2]="4 32G 00:30:00"
  [f2_supp3]="4 32G 00:30:00"
  # Figure 4
  [f4_01_clones]="8 64G 00:45:00"   [f4_02_objects]="8 24G 00:30:00"
  [f4_02_tcr]="8 20G 00:30:00"      [f4_03_dom]="8 16G 00:30:00"
  [f4_04_metrics]="4 12G 00:30:00"  [f4_05_shm]="8 12G 00:30:00"
  [f4_06_base]="8 128G 01:00:00"    [f4_06_bygc]="8 144G 00:45:00"
  [f4_07_trees]="8 96G 01:00:00"    [f4_08_patdist]="8 16G 00:30:00"
  [f4_09_shape]="4 16G 00:30:00"    [f4_10_prep]="8 12G 00:30:00"
  [f4_10_plot]="4 16G 00:30:00"     [f4_11_spread]="4 16G 00:30:00"
  [f4_11_join]="8 16G 00:45:00"     [f4_12_member]="4 16G 00:30:00"
  [f4_12_gcdist]="4 16G 00:30:00"   [f4_13_isotype]="4 16G 00:30:00"
  [f4_s04_vgene]="8 16G 00:30:00"   [f4_s04_plot]="2 4G 00:30:00"    [f4_14_figure]="4 28G 00:30:00"
  # Figure 3 (estimate: loads both combined objects; clone statistics and 200 diversity bootstraps)
  [f3_tcr]="4 48G 02:00:00"
  # Figure 5
  [f5_01_object]="8 72G 00:30:00"   [f5_02_trees]="8 64G 00:30:00"
  [f5_03_export]="4 8G 00:30:00"    [f5_04_deg]="4 12G 00:30:00"
  [f5_05_prog]="4 4G 00:30:00"      [f5_06_figure]="4 16G 00:30:00"
  [f5_07_export]="4 16G 00:30:00"
  [f5_07_trees]="18 108G 21-00:00:00"  [f5_07_analyze]="18 108G 04:00:00"
  [f5_t2]="2 8G 00:30:00"
  [f5_s05_comp]="8 96G 01:00:00"    [f5_s05_plot]="2 8G 00:30:00"
  [f5_s07_comp]="8 48G 00:30:00"    [f5_s07_plot]="2 8G 00:30:00"
)
DEFAULT_RES="4 32G 01:00:00"

# ---- job submission -------------------------------------------------------------------------------
# Every job has a name. The name decides when a step counts as done:
#   .done/<name>         exists after the job finished without error. The step is skipped next time.
#   .done/<name>.jobid   holds the ID of the last submission. A step that is still queued or running is reused.
# Delete .done/ (or set FORCE=1) to rebuild everything.

# res_for NAME   Resource row of a job. A name such as pre_merge_kh01_bcr uses the row of the longest matching prefix (pre_merge).
res_for() {
  local k="$1"
  while [[ -n "$k" ]]; do
    if [[ -n "${RES[$k]+x}" ]]; then echo "${RES[$k]}"; return 0; fi
    [[ "$k" == *_* ]] || break
    k="${k%_*}"
  done
  echo "$DEFAULT_RES"
}

next_dry_id() { local n; n=$(( $(cat logs/.dry_counter) + 1 )); echo "$n" > logs/.dry_counter; echo "J$n"; }

# claim NAME -> returns 0 when the step must be submitted; prints the reused ID (or nothing) and returns 1 otherwise
claim() {
  local name="$1" old
  [[ "$FORCE" == "1" ]] && return 0
  if [[ -e ".done/$name" ]]; then echo "[skip] $name (already done)" >&2; echo ""; return 1; fi
  if [[ "$DRY_RUN" != "1" && -f ".done/$name.jobid" ]]; then
    old="$(cat ".done/$name.jobid")"
    if squeue -h -j "$old" 2>/dev/null | grep -q .; then echo "[reuse] $name (job $old is queued or running)" >&2; echo "$old"; return 1; fi
  fi
  return 0
}

# sub NAME "DEP_IDS" COMMAND...    Submit one command. Prints the job ID.
sub() {
  local name="$1" deps="$2"; shift 2
  local reused
  if ! reused="$(claim "$name")"; then echo "$reused"; return 0; fi
  local res cpus mem time id
  res="$(res_for "$name")"
  read -r cpus mem time <<< "$res"
  deps="$(echo $deps)"                       # trim empty entries
  local depopt=()
  [[ -n "$deps" ]] && depopt=(--dependency="afterok:${deps// /:}")
  if [[ "$DRY_RUN" == "1" ]]; then
    id=$(next_dry_id)
    echo "[dry] $id $name  after=[${deps}]  ${cpus}cpu ${mem} ${time}  :: $*" >&2
  else
    id=$(sbatch --parsable $SBATCH_COMMON ${depopt[@]+"${depopt[@]}"} \
      --job-name="$name" --cpus-per-task="$cpus" --mem="$mem" --time="$time" \
      --output="logs/${name}_%j.out" --error="logs/${name}_%j.err" \
      --wrap="cd '$ROOT' && $* && touch '$ROOT/.done/$name'") || { echo "ERROR: sbatch failed for $name" >&2; exit 1; }
    echo "$id" > ".done/$name.jobid"
  fi
  echo "$name $id" >> logs/submitted_jobs.txt
  echo "$id"
}

# subs NAME "DEP_IDS" SBATCH_OPTIONS... [--wrap=CMD]    Submit an array or GPU job. Give the command with --wrap, or as a bash
# script on standard input (a here-document).
subs() {
  local name="$1" deps="$2"; shift 2
  local reused
  if ! reused="$(claim "$name")"; then echo "$reused"; return 0; fi
  deps="$(echo $deps)"
  local depopt=() id
  [[ -n "$deps" ]] && depopt=(--dependency="afterok:${deps// /:}")
  if [[ "$DRY_RUN" == "1" ]]; then
    id=$(next_dry_id)
    echo "[dry] $id $name  after=[${deps}]  :: sbatch ${*:1:5}" >&2
  else
    id=$(sbatch --parsable $SBATCH_COMMON ${depopt[@]+"${depopt[@]}"} --job-name="$name" "$@") || { echo "ERROR: sbatch failed for $name" >&2; exit 1; }
    echo "$id" > ".done/$name.jobid"
    # A tiny job that marks the step as done once every task of the array has finished.
    sbatch --parsable $SBATCH_COMMON --dependency="afterok:$id" --job-name="done_$name" \
      --cpus-per-task=1 --mem=100M --time=00:05:00 --output=/dev/null \
      --wrap="touch '$ROOT/.done/$name'" > /dev/null || { echo "ERROR: sbatch failed for done_$name" >&2; exit 1; }
  fi
  echo "$name $id" >> logs/submitted_jobs.txt
  echo "$id"
}

r()  { local name="$1" deps="$2" script="$3"; sub "$name" "$deps" "Rscript $script"; }
py() { local name="$1" deps="$2" script="$3"; sub "$name" "$deps" "\"\$PYTHON_BIN\" $script"; }

# ---- steps from other folders ---------------------------------------------------------------------------
declare -A ID=()            # job IDs of the steps submitted (or reused) by this run
prereq() { [[ "$SKIP_PREREQ" == "1" ]] && return 0; "$@"; }
# child_ids RUNNER [ARGS]  Run another run.sh and print the job IDs that its last step produces.
child_ids() { RUNNER_MODE=ids bash "$ROOT/$1" "${@:2}"; }
# emit_ids "IDS"  Last line of every run.sh.
emit_ids() {
  local ids; ids="$(echo $*)"
  if [[ "$RUNNER_MODE" == "ids" ]]; then echo "$ids"
  else echo >&2; echo "Done submitting. Job IDs: logs/submitted_jobs.txt   Logs: logs/   Finished steps: .done/" >&2; fi
}

# ---- datasets and software ---------------------------------------------------------------------------------
# Link raw_data/ to RAW_DATA_DIR.
if [[ -n "${RAW_DATA_DIR:-}" ]]; then
  if [[ ! -d "$RAW_DATA_DIR" ]]; then echo "ERROR: RAW_DATA_DIR ($RAW_DATA_DIR) is not a folder. Edit config.sh." >&2; exit 1; fi
  if [[ -e raw_data && ! -L raw_data ]]; then echo "ERROR: raw_data exists and is not a link. Remove it, or unset RAW_DATA_DIR." >&2; exit 1; fi
  [[ "$DRY_RUN" == "1" ]] || ln -sfn "$(cd "$RAW_DATA_DIR" && pwd)" raw_data
fi

NEED_MISSING=0
# need LABEL REL...        Datasets, relative to raw_data/.
need() {
  local label="$1" rel; shift
  for rel in "$@"; do
    [[ -e "raw_data/$rel" ]] || { echo "MISSING dataset ($label): raw_data/$rel" >&2; NEED_MISSING=$((NEED_MISSING + 1)); }
  done
}
# need_built LABEL PATH... Files that an earlier step must have made, relative to the folder that holds config.sh.
need_built() {
  local label="$1" p; shift
  for p in "$@"; do
    [[ -e "$p" ]] || { echo "MISSING built file ($label): $p" >&2; NEED_MISSING=$((NEED_MISSING + 1)); }
  done
}
finish_needs() {
  if (( NEED_MISSING > 0 )) && [[ "$DRY_RUN" != "1" ]]; then
    echo "ERROR: $NEED_MISSING dataset path(s) missing. Set RAW_DATA_DIR in config.sh. Layout: RAW_DATA_LAYOUT.md" >&2; exit 1
  fi
  if [[ "$DRY_RUN" != "1" && ! -d "${SIRUP_PATH:-/nonexistent}/R" ]]; then
    echo "ERROR: SIRUP_PATH (${SIRUP_PATH:-unset}) is not a SIRUP clone. Edit config.sh." >&2; exit 1
  fi
}
needs_imgt()        { need "$1" imgt_germlines/human/vdj/imgt_human_IGHV.fasta; }
needs_spaceranger() { need "$1" mg_thymus_visium engblom_tonsil; }
needs_fig2_extra()  { need "$1" yasumizu_thymus badosa_tonsil; }
needs_thymus_tables() {   # first-pass tables for processing_thymus: raw reads, or built tables
  if [[ "$SKIP_PREPROCESS" == "1" ]]; then
    need_built "$1" preprocessing_rad/igblast_unified/kh01/bcr.tsv.gz preprocessing_rad/igblast_unified/kh02/bcr.tsv.gz \
      preprocessing_rad/igblast_unified/kh01/tcr.tsv.gz preprocessing_rad/igblast_unified/kh02/tcr.tsv.gz
  else need "$1" ont_visium_fastq; fi
}
needs_tonsil_table() {
  if [[ "$SKIP_PREPROCESS" == "1" ]]; then need_built "$1" preprocessing_rad/engblom_public/unified/bcr_tcr.tsv.gz
  else need "$1" engblom_tonsil/vdj/Tonsil_all_alignment_customized_hit_des.tsv.gz engblom_tonsil/vdj/Tonsil-descrsR1-ST-Barcode.tsv.gz engblom_igblast_reference/manifest.json; fi
}
needs_processing() { [[ "$SKIP_PREREQ" == "1" ]] && return 0; needs_imgt "$1"; needs_thymus_tables "$1"; needs_tonsil_table "$1"; }
