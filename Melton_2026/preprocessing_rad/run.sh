#!/usr/bin/env bash
# Raw reads -> first-pass IgBLAST tables.
#   bash preprocessing_rad/run.sh [thymus|tonsil|all]      (default: all)
#   thymus : Nanopore reads of the MG thymus (KH01, KH02) -> RAD demultiplexing -> IgBLAST (BCR + TCR tables)
#   tonsil : authors' MiXCR targets of the public Engblom tonsil data -> tagged FASTA -> IgBLAST
# Written from the code. It has never been run with raw reads. See README.md in this folder.
# Environment variables: see lib/common.sh.
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
source "$ROOT/lib/common.sh"
PART="${1:-all}"
PRE=preprocessing_rad
ids=""

if [[ "$PART" == "thymus" || "$PART" == "all" ]]; then
  need preprocessing_thymus ont_visium_fastq
fi
if [[ "$PART" == "tonsil" || "$PART" == "all" ]]; then
  need preprocessing_tonsil engblom_tonsil/vdj/Tonsil_all_alignment_customized_hit_des.tsv.gz \
    engblom_tonsil/vdj/Tonsil-descrsR1-ST-Barcode.tsv.gz engblom_igblast_reference/manifest.json
fi
finish_needs

if [[ "$PART" == "thymus" || "$PART" == "all" ]]; then
  # Thymus RAD demultiplexing. The controller is a coordinator job; it submits its own worker jobs.
  t_inv=$(sub pre_thy_inv "" "python3 $PRE/thymus_rad_demux/scripts/build_inputs_inventory.py --root $PRE/thymus_rad_demux && python3 $PRE/thymus_rad_demux/scripts/configure_run.py --root $PRE/thymus_rad_demux")
  t_rad=$(sub pre_thy_rad "$t_inv" "python3 -B $PRE/thymus_rad_demux/scripts/pipeline_controller.py --root $PRE/thymus_rad_demux")
  # IgBLAST reference (needs internet) and the frozen run configuration for KH01 and KH02.
  t_ref=$(sub pre_ref "" "python3 $PRE/igblast_unified/scripts/build_reference.py")
  t_init=$(sub pre_init "$t_rad $t_ref" "IGBLAST_EXPERIMENTS=kh01,kh02 python3 $PRE/igblast_unified/scripts/initialize_run.py --root $PRE/igblast_unified --freeze")
  # Chunk, annotate and merge (the three scientific scripts, run directly; chunks = ceil(records / 100000)).
  declare -A NCHUNK=([kh01]=128 [kh02]=163)
  for e in kh01 kh02; do
    t_prep=$(sub "pre_prep_$e" "$t_init" "python3 -B $PRE/igblast_unified/scripts/prepare_chunks.py --root $PRE/igblast_unified --experiment $e")
    for rec in bcr tcr; do
      t_ann=$(subs "pre_ann_${e}_$rec" "$t_prep" --array=0-$((NCHUNK[$e] - 1)) --cpus-per-task=1 --mem=8G --time=01:00:00 \
        --output="logs/pre_ann_${e}_${rec}_%A_%a.out" \
        --wrap="cd '$ROOT' && python3 -B $PRE/igblast_unified/scripts/annotate_chunk.py --root $PRE/igblast_unified --experiment $e --receptor $rec --chunk-index \$SLURM_ARRAY_TASK_ID")
      t_mrg=$(sub "pre_merge_${e}_$rec" "$t_ann" "python3 -B $PRE/igblast_unified/scripts/merge_experiment.py --root $PRE/igblast_unified --experiment $e --receptor $rec")
      ids="$ids $t_mrg"
    done
  done
fi

if [[ "$PART" == "tonsil" || "$PART" == "all" ]]; then
  # The IgBLAST reference folder is a dataset: see RAW_DATA_LAYOUT.md.
  t_eng=$(sub pre_engblom "" "python3 -B $PRE/engblom_public/engblom_to_igblast.py --run-igblast --cpus 4 --references \"\$ENGBLOM_IGBLAST_REFERENCE\"")
  ids="$ids $t_eng"
fi
emit_ids "$ids"
