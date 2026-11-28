#!/usr/bin/env bash
# Figure 2 (gene expression of MG thymus and tonsil) and its supplementary figures and tables.
#   bash fig_2_gex/run.sh
# This script also submits what Figure 2 needs from other folders: the processed AIRR tables and the BCR clones
# of Figure 4 (step 01). Use SKIP_PREREQ=1 if they are already built. Environment variables: see lib/common.sh.
# cell2location needs the Python environment named in config.sh and one GPU.
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$ROOT/lib/common.sh"
source "$ROOT/lib/steps.sh"
needs_spaceranger fig_2_gex
needs_fig2_extra fig_2_gex
needs_imgt fig_2_gex
needs_processing fig_2_gex
need fig_2_gex badosa_tonsil/scRNA-seq
finish_needs

F2=fig_2_gex
# Seurat objects, clones, SIRUP objects and cell2location (see lib/steps.sh).
step_f2_objects

# Analyses on the finished objects.
f2_03=$(r f2_03_deg   "${ID[f2_ingest]:-}" $F2/03_pseudobulk_deg_gsea/scripts/gc_pseudobulk_deg_gsea.R)
f2_04a=$(r f2_04_prop "$f2_03" $F2/04_polygon_summaries/scripts/compute_region_celltype_proportions.R)
f2_04c=$(r f2_04_poly "$f2_04a" $F2/04_polygon_summaries/scripts/polygon_summaries.R)
f2_04b=$(r f2_04_perm "$f2_04c" $F2/04_polygon_summaries/scripts/permanova_composition.R)
f2_05a=$(r f2_05_xcor "$f2_04c" $F2/05_gc_crosscorrelation/scripts/compute_gc_crosscorrelation.R)
f2_05b=$(r f2_05_test "$f2_05a" $F2/05_gc_crosscorrelation/scripts/test_gc_correlation_contrast.R)
f2_s4a=$(r f2_s04_sec "${ID[f2_ingest]:-}" $F2/supp_04_spatial_autocorrelation/scripts/section_moran.R)
f2_s4b=$(r f2_s04_spa "${ID[f2_ingest]:-}" $F2/supp_04_spatial_autocorrelation/scripts/spatial_moran.R)

# Tables and figures.
f2_t1=$(r f2_t1_gsea "$f2_03" $F2/subfigures/supp/supp_table_1_gsea/scripts/make_supp_table_1_gsea.R)
ALL2="$f2_03 $f2_04b $f2_04c $f2_05b $f2_s4a $f2_s4b $f2_t1"
f2_fig=$(r f2_fig2  "$ALL2" $F2/subfigures/scripts/build_fig2.R)
f2_sp1=$(r f2_supp1 "$ALL2" $F2/subfigures/supp/supp_1_morans_I/scripts/plot_supp_1_morans_I.R)
f2_sp2=$(r f2_supp2 "$ALL2" $F2/subfigures/supp/supp_2_deconvolution/scripts/plot_supp_2_deconvolution.R)
f2_sp3=$(r f2_supp3 "$ALL2" $F2/subfigures/supp/supp_3_ifn_score/scripts/plot_supp_3_ifn_score.R)
emit_ids "$f2_fig $f2_sp1 $f2_sp2 $f2_sp3"
