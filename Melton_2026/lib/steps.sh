#!/usr/bin/env bash
# Steps that more than one figure needs. Source this file after lib/common.sh. Do not run it.
#
# Each step function submits its jobs once per run and keeps the job IDs in the ID array.
# A step that is already done (.done/) or already queued is not submitted again, so the run.sh scripts
# of the figures can be run in any order and they do not repeat each other's work.

# ---- raw reads -> processed AIRR tables -------------------------------------------------------------------
step_processing() {       # ID[pt] = thymus tables, ID[pn] = tonsil table
  [[ -n "${ID[pt]+x}" ]] && return 0
  ID[pt]="$(child_ids processing_thymus/run.sh)"
  ID[pn]="$(child_ids processing_tonsil/run.sh)"
}

# ---- Seurat objects for the Visium sections (Figure 2 folder, step 00) -------------------------------------
# Figures 3, 4 and 5 read the 8 original sections through fig_4_bcr/inputs/processed_objects.
link_figure4_objects() {
  [[ "$DRY_RUN" == "1" ]] && return 0
  mkdir -p fig_4_bcr/inputs/processed_objects
  local s
  for s in thymus_slice1 thymus_slice2 tonsil_12 tonsil_16 tonsil_17 tonsil_21 tonsil_31 tonsil_32; do
    ln -sfn "../../../fig_2_gex/00_processing/objects/${s}_processed_seurat.rds" \
      "fig_4_bcr/inputs/processed_objects/${s}_processed_seurat.rds"
  done
}
step_f2_proc_orig() {     # the 2 MG thymus slices and the 6 Engblom tonsil sections
  [[ -n "${ID[f2_proc1]+x}" ]] && return 0
  ID[f2_proc1]="$(r f2_00_orig "" fig_2_gex/00_processing/scripts/process_original_samples.R)"
  link_figure4_objects
}
step_f2_proc_add() {      # the 2 Yasumizu and 2 Badosa sections
  [[ -n "${ID[f2_proc2]+x}" ]] && return 0
  ID[f2_proc2]="$(r f2_00_add "" fig_2_gex/00_processing/scripts/process_additional_samples.R)"
}

# ---- Figure 4 objects (clones, then the combined BCR + TCR objects) -------------------------------------------
step_f4_clones() {
  [[ -n "${ID[f4_clones]+x}" ]] && return 0
  prereq step_processing
  prereq step_f2_proc_orig
  ID[f4_clones]="$(r f4_01_clones "${ID[pt]:-} ${ID[pn]:-} ${ID[f2_proc1]:-}" fig_4_bcr/01_clone_building/scripts/build_base_objects_with_clones.R)"
}
step_f4_objects() {
  [[ -n "${ID[f4_objects]+x}" ]] && return 0
  step_f4_clones
  prereq step_processing
  prereq step_f2_proc_orig
  # The TCR objects are put into the combined objects by the next job, which deletes them.
  ID[f4_tcr]="$(r f4_02_tcr "${ID[pt]:-} ${ID[pn]:-} ${ID[f2_proc1]:-}" fig_4_bcr/02_build_sirup_objects/scripts/build_tcr_multisample_objects.R)"
  ID[f4_objects]="$(r f4_02_objects "${ID[f4_clones]:-} ${ID[f4_tcr]:-}" fig_4_bcr/02_build_sirup_objects/scripts/build_multisample_objects.R)"
}

# ---- Figure 2 objects (gene-expression objects with cell types; cell2location needs one GPU) -------------------------
step_f2_objects() {       # ID[f2_obj], ID[c2l_run], ID[c2l_fit], ID[f2_ingest]
  [[ -n "${ID[f2_ingest]+x}" ]] && return 0
  if [[ "$DRY_RUN" != "1" && -z "${GPU_PARTITION:-}" ]]; then
    echo "ERROR: GPU_PARTITION is not set in config.sh. cell2location needs one GPU." >&2; exit 1
  fi
  local F2="fig_2_gex"
  step_f2_proc_orig
  step_f2_proc_add
  prereq step_f4_clones
  ID[f2_obj]="$(r f2_01_objects "${ID[f4_clones]:-} ${ID[f2_proc1]:-} ${ID[f2_proc2]:-}" $F2/01_build_objects/scripts/build_fig2_objects.R)"
  # cell2location: reference signatures (public Badosa atlas), then the spatial fit.
  local refin c2l_in
  refin="$(r f2_02_refin "" $F2/02_deconvolution/scripts/cell2location/prepare_badosa_reference.R)"
  c2l_in="$(r f2_02_in "${ID[f2_obj]}" $F2/02_deconvolution/scripts/cell2location/prepare_cell2location_inputs.R)"
  ID[c2l_fit]="$(subs f2_02_c2l_ref "$refin" --partition="$GPU_PARTITION" --gres=gpu:1 --cpus-per-task=4 --mem=72G --time=05:30:00 \
    --output=logs/f2_02_c2l_ref_%j.out \
    --wrap="cd '$ROOT' && \"\$PYTHON_BIN\" $F2/02_deconvolution/scripts/cell2location/fit_cell2location_reference.py")"
  ID[c2l_run]="$(subs f2_02_c2l_run "$c2l_in ${ID[c2l_fit]}" --partition="$GPU_PARTITION" --gres=gpu:1 --cpus-per-task=4 --mem=8G --time=01:15:00 \
    --output=logs/f2_02_c2l_run_%j.out \
    --wrap="cd '$ROOT' && \"\$PYTHON_BIN\" $F2/02_deconvolution/scripts/cell2location/run_cell2location_spatial.py")"
  ID[f2_ingest]="$(r f2_02_ingest "${ID[c2l_run]} ${ID[f2_obj]}" $F2/02_deconvolution/scripts/ingest_cell2location_into_objects.R)"
}
