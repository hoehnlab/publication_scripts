#!/usr/bin/env bash
# Figure 4 (BCR repertoires of MG thymus and tonsil) and its supplementary figures.
#   bash fig_4_bcr/run.sh
# This script also submits what Figure 4 needs from other folders: the processed AIRR tables and the Seurat
# objects of Figure 2 (step 00). Use SKIP_PREREQ=1 if they are already built. Environment variables: see lib/common.sh.
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$ROOT/lib/common.sh"
source "$ROOT/lib/steps.sh"
needs_spaceranger fig_4_bcr
needs_imgt fig_4_bcr
needs_processing fig_4_bcr
finish_needs

F4=fig_4_bcr
# Clones, then the combined BCR + TCR SIRUP objects (see lib/steps.sh).
step_f4_objects
poly="${ID[f4_objects]:-}"

dom=$(r f4_03_dom     "$poly" $F4/03_gc_dominance/scripts/run_ms_dominance.R)
met=$(r f4_04_metrics "$dom"  $F4/04_gc_metrics/scripts/run_ms_gc_metrics.R)
shm=$(r f4_05_shm     "$dom"  $F4/05_shm/scripts/run_ms_shm.R)
base=$(r f4_06_base   "$shm"  $F4/06_baseline_selection/scripts/baseline_selection_pressure.R)
basegc=$(r f4_06_bygc "$shm"  $F4/06_baseline_selection/scripts/baseline_selection_pressure_by_gc.R)
trees=$(r f4_07_trees "$shm"  $F4/07_tree_building/scripts/build_bcr_trees.R)
pat=$(r f4_08_patdist "$trees" $F4/08_patristic_distance/scripts/build_patristic_distance_panels.R)
shape=$(r f4_09_shape "$trees $base" $F4/09_tree_shape/scripts/bcr_tree_shape_metrics.R)
tprep=$(r f4_10_prep  "$trees" $F4/10_tree_spatial/scripts/prepare_paired_trees.R)
tplot=$(r f4_10_plot  "$tprep" $F4/10_tree_spatial/scripts/plot_paired_trees.R)
spread=$(r f4_11_spread "$poly" $F4/11_clone_spatial_stats/scripts/clone_spatial_spread.R)
join=$(r f4_11_join   "$poly" $F4/11_clone_spatial_stats/scripts/clone_join_count.R)
memb=$(r f4_12_member "$poly" $F4/12_multi_gc_clones/scripts/clone_gc_membership.R)
gcd=$(r f4_12_gcdist  "$poly" $F4/12_multi_gc_clones/scripts/multi_gc_pairwise_distance.R)
iso=$(r f4_13_isotype "$poly" $F4/13_c_call_isotype/scripts/c_call_gc_stacked_bar.R)
# Supplementary analyses. The V-gene table is also read by the Figure 4 panel script.
vg=$(r f4_s04_vgene   "$poly" $F4/supp_04_v_gene_usage/scripts/v_gene_usage.R)
vgp=$(r f4_s04_plot   "$vg" $F4/subfigures/supp/supp_4_v_gene_usage/scripts/plot_supp_4_v_gene_usage.R)
f4_fig=$(r f4_14_figure "$shm $met $dom $base $basegc $pat $shape $tplot $spread $join $memb $gcd $iso $vg" $F4/subfigures/build_fig4_panels.R)
emit_ids "$f4_fig $vgp"
