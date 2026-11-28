#!/usr/bin/env bash
# Figure 5 (MG thymus clones shared with blood) and its supplementary figures and tables.
#   bash fig_5_mg/run.sh
# This script also submits what Figure 5 needs from other folders: the processed thymus AIRR tables and the Seurat objects
# of Figure 2 (step 00). Use SKIP_PREREQ=1 if they are already built.
# Environment variables: see lib/common.sh.
# TyCHE (Figure 5, panels g to i) takes weeks, so it is off by default. RUN_TYCHE=1 bash fig_5_mg/run.sh also submits it
# (needs BEAST_BIN_DIR and TYCHE_RSCRIPT in config.sh). Without it, the Figure 5 sheet is built only when
# fig_5_mg/07_tyche/analysis/*_mcc_trees.rds already exists.
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$ROOT/lib/common.sh"
source "$ROOT/lib/steps.sh"
needs_spaceranger fig_5_mg
needs_imgt fig_5_mg
needs_processing fig_5_mg
need fig_5_mg bulk_bcr
RUN_TYCHE="${RUN_TYCHE:-0}"
if [[ "$RUN_TYCHE" == "1" && "$DRY_RUN" != "1" && -z "${BEAST_BIN_DIR:-}" ]]; then
  echo "ERROR: BEAST_BIN_DIR is not set in config.sh. The TyCHE step needs BEAST 2.7.7." >&2; exit 1
fi
finish_needs

F5=fig_5_mg
prereq step_processing
prereq step_f2_proc_orig

o=$(r f5_01_object "${ID[f2_proc1]:-} ${ID[pt]:-}" $F5/01_build_object/scripts/build_from_raw.R)
t=$(r f5_02_trees  "$o" $F5/02_trees/scripts/build_trees.R)
e=$(r f5_03_export "$o" $F5/03_gc_exporters/scripts/gc_exporters.R)
d=$(r f5_04_deg    "$o" $F5/04_gc_pseudobulk_deg/scripts/gc_blood_connected_pseudobulk_deg.R)
p=$(r f5_05_prog   "$e $d" $F5/05_gc_programs/scripts/gc_proliferation_dose_response.R)
ids="$p"
fig_deps="$t $d $p"
if [[ "$RUN_TYCHE" == "1" ]]; then
  # TyCHE: clone sets, BEAST time trees (long job), then the summaries that Figure 5 reads.
  tx=$(r f5_07_export "$o" $F5/07_tyche/scripts/export_clones_for_tyche.R)
  tt=$(sub f5_07_trees "$tx" "\"\$TYCHE_RSCRIPT\" $F5/07_tyche/scripts/run_tyche.R")
  ta=$(sub f5_07_analyze "$tt" "\"\$TYCHE_RSCRIPT\" $F5/07_tyche/scripts/analyze_trees.R")
  fig_deps="$fig_deps $ta"
fi
if [[ "$RUN_TYCHE" == "1" ]] || compgen -G "$F5/07_tyche/analysis/*_mcc_trees.rds" > /dev/null; then
  f5_fig=$(r f5_06_figure "$fig_deps" $F5/06_figure/scripts/build_fig5.R)
  ids="$ids $f5_fig"
else
  echo "NOTE: skipping fig_5_mg/06_figure (Figure 5 sheet): no TyCHE output in fig_5_mg/07_tyche/analysis/." >&2
  echo "      Run RUN_TYCHE=1 bash fig_5_mg/run.sh to build it, or put the TyCHE output there." >&2
fi
ids="$ids $(r f5_t2 "$d" $F5/subfigures/supp/supp_table_2_blood_connected_egc_gsea/scripts/make_supp_table_2.R)"
s5=$(r f5_s05_comp "$o" $F5/supp_05_exported_clone_bubble/scripts/exported_clone_bubble.R)
ids="$ids $(r f5_s05_plot "$s5" $F5/subfigures/supp/supp_5_exported_clone_bubble/scripts/plot_supp_5_exported_clone_bubble.R)"
# Supp 7: clonal overlap (spatial thymus vs bulk thymus, same and different patient). Reads the thymus pRESTO tables
# and the bulk BCR tables, not the Figure 5 object.
s7=$(r f5_s07_comp "${ID[pt]:-}" $F5/supp_07_clonal_overlap_venn/scripts/clonal_overlap_venn.R)
ids="$ids $(r f5_s07_plot "$s7" $F5/subfigures/supp/supp_7_clonal_overlap_venn/scripts/plot_supp_7_venn.R)"
emit_ids "$ids"
