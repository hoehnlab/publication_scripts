# preprocessing_rad — raw reads to first-pass IgBLAST tables

`preprocessing_rad/run.sh` runs this stage. The `run.sh` of `processing_thymus` and `processing_tonsil` submit it first. It turns the raw reads into the
tables that `processing_thymus/` and `processing_tonsil/` read.
All paths are relative to `ANALYSIS_ROOT` (set in `config.sh`). Datasets come from `RAW_DATA_DIR`
(see `../RAW_DATA_LAYOUT.md`).

| Folder | Step | Output used later |
|---|---|---|
| `thymus_rad_demux/` | MG thymus (KH01, KH02): Nanopore reads → RAD demultiplexing (16-nt barcode, 12-nt UMI) | `rad/<group>/*.fq.gz` |
| `igblast_unified/` | RAD reads → chunks → IgBLAST 1.22.0 (BCR and TCR passes) → one table per experiment and receptor | `kh01/bcr.tsv.gz`, `kh01/tcr.tsv.gz`, `kh02/…` (read by `processing_thymus`) |
| `engblom_public/` | Authors' MiXCR targets → tagged FASTA → IgBLAST | `unified/bcr_tcr.tsv.gz` (read by `processing_tonsil`) |

## Run order (inside `run.sh`)

1. `build_inputs_inventory.py` lists the Nanopore pass FASTQs. `configure_run.py` freezes the groups.
2. `pipeline_controller.py` is a coordinator job. It submits its own RAD worker jobs and exits when
   all groups finish.
3. `build_reference.py` builds the IgBLAST reference (needs internet). `initialize_run.py --freeze`
   writes the frozen run configuration for `kh01` and `kh02`.
4. For each experiment: `prepare_chunks.py`, then one Slurm array of `annotate_chunk.py` per receptor
   (one task per chunk of 100,000 reads), then `merge_experiment.py`.
5. `engblom_to_igblast.py --run-igblast` makes the public-tonsil table.

## Software you must provide

- **RAD** (the command-line program). Build it from the RAD repository (https://github.com/indianewok/rad, branch `dev`) at the commit `1d1cdad8ec56d0fc0351793b239e22b233c7371e`
  (version 1.0.2). Put the program at `preprocessing_rad/thymus_rad_demux/software/rad-dev/build/rad`.
- **IgBLAST 1.22.0**, **pRESTO**, **vsearch** and **MUSCLE** (see `../config.sh`).

## Notes

- All paths are relative to `ANALYSIS_ROOT` or `raw_data/`. The scratch folder is `$TMPDIR`.
- `igblast_unified/scripts/initialize_run.py` runs the experiments in `IGBLAST_EXPERIMENTS`
  (default `kh01,kh02`). The inventory file is `igblast_unified/inputs_RAD_FASTQ_paths.tsv`.
  `thymus_rad_demux/scripts/build_inputs_inventory.py` writes the inventory of the Nanopore pass FASTQs
  that `configure_run.py` reads.
- The Slurm account and partition come from `SLURM_ACCOUNT` and `SLURM_PARTITION` (`config.sh`).
  `pipeline_controller.py` submits its worker jobs with `--wrap`.
- `run.sh` runs `prepare_chunks.py`, `annotate_chunk.py` and `merge_experiment.py` directly, as one Slurm
  array per experiment and receptor. The chunk counts (`NCHUNK`) are `ceil(reads / 100000)`.
- `pipeline_controller.py` also runs an IgBLAST pass and merges. Only the RAD output is used later.
- `build_reference.py` downloads IMGT and NCBI files and needs internet access.
- `engblom_to_igblast.py` checks the SHA-256 of a pre-built IgBLAST reference folder. That folder is a
  dataset (`engblom_igblast_reference/`). It is not built here.
