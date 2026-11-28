#!/usr/bin/env bash
# pRESTO consensus-parameter sweep and its figure (supplementary figure).
#   bash presto_param_sweep/run.sh
# Needs the processed AIRR tables of processing_thymus and processing_tonsil. This script submits them first.
# Environment variables: see lib/common.sh.
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$ROOT/lib/common.sh"
source "$ROOT/lib/steps.sh"
needs_imgt presto_param_sweep
needs_processing presto_param_sweep
finish_needs

prereq step_processing
S=presto_param_sweep
# Environment of every sweep job (the arm and the chain are read by 00_config.R).
SWEEP_ENV="export PATH=\${PRESTO_BIN_DIR:+\$PRESTO_BIN_DIR:}\$PATH OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 SIRUP_SWEEP_ARM=umi_support"

t2ids=""
for chain in bcr trb; do
  # Inputs and grid of this chain (the chain is read by 00_config.R).
  s1=$(sub "sweep_01_prep_$chain" "${ID[pt]:-} ${ID[pn]:-}" "SIRUP_SWEEP_CHAIN=$chain Rscript $S/01f_prep_umisup_inputs.R")
  s2=$(sub "sweep_02_grid_$chain" "$s1" "SIRUP_SWEEP_CHAIN=$chain Rscript $S/02_make_grid.R")
  # Tier 1: one task per (sample, identity). 8 samples x 8 identities = 64 tasks per chain.
  t1=$(subs "sweep_t1_$chain" "$s2" --array=1-64 --cpus-per-task=5 --mem=12G --time=00:30:00 --requeue \
    --output="logs/sweep_t1_${chain}_%A_%a.out" \
    --wrap="cd '$ROOT' && $SWEEP_ENV SIRUP_SWEEP_CHAIN=$chain && Rscript --vanilla $S/03_run_tier1.R")
  # Tier 2: score every tier-1 cell.
  t2=$(subs "sweep_t2_$chain" "$t1" --cpus-per-task=4 --mem=4G --time=00:30:00 --requeue \
    --output="logs/sweep_t2_${chain}_%j.out" \
    --wrap="cd '$ROOT' && $SWEEP_ENV SIRUP_SWEEP_CHAIN=$chain && Rscript --vanilla $S/04_score_tier2.R")
  t2ids="$t2ids $t2"
done
s12=$(subs sweep_12_data "$t2ids" --cpus-per-task=4 --mem=4G --time=00:15:00 --output="logs/sweep_12_data_%j.out" \
  --wrap="cd '$ROOT' && export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 && Rscript --vanilla $S/12_figure_data.R")
sw14=$(r sweep_14_pub "$s12" $S/14_pub_figure.R)
emit_ids "$sw14"
