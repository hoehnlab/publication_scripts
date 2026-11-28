# Melton 2026 — analysis scripts

This folder holds the scripts and the configuration to reproduce the analyses and figures of the SIRUP
paper. Each figure folder has its own `run.sh`. It submits the jobs of that figure to a Slurm cluster:

```bash
bash fig_2_gex/run.sh        # Figure 2
bash fig_3_tcr/run.sh        # Figure 3
bash fig_4_bcr/run.sh        # Figure 4
bash fig_5_mg/run.sh         # Figure 5
bash presto_param_sweep/run.sh   # parameter-sweep supplement
```

Every figure builds on its own. Each `run.sh` also submits the steps that it needs from other folders. A step that
is already done is skipped, and a step that another `run.sh` has already queued is reused. So you can run the
figures in any order, and nothing is computed twice.

## Layout

| Folder | Content | Paper figure |
|---|---|---|
| `preprocessing_rad/` | Raw reads to first-pass IgBLAST tables: RAD demultiplexing, unified IgBLAST, Engblom public tonsil | — |
| `processing_thymus/` | pRESTO + IgBLAST consensus for the two MG thymus slices (BCR, TCR) | — |
| `processing_tonsil/` | Same pipeline for the public Engblom tonsil table (BCR, TCR) | — |
| `presto_param_sweep/` | Consensus-parameter sweep and its figures | Supplement |
| `fig_2_gex/` | Gene expression: Seurat objects, cell2location, DEG/GSEA, Moran's I | Figure 2 |
| `fig_3_tcr/` | Spatial TCR repertoires: regions, V-gene usage, diversity, clonal spread | Figure 3 |
| `fig_4_bcr/` | BCR clones, dominance, SHM, selection, trees, spatial statistics | Figure 4 |
| `fig_5_mg/` | MG thymus clones shared with blood, GC exporters, TyCHE panels | Figure 5 |

Each `fig_*` folder has numbered step folders. Each step folder has `scripts/`
(the code). Each script writes its results to the `analysis/` folder of its step.
`00_shared/scripts/` holds the shared path files. `SOFTWARE_VERSIONS.md` lists the
package versions used.

## Contents

- The scripts, the `run.sh` of each folder, the shared helpers in `lib/`, and the configuration (`config.sh`).
- The hand-drawn germinal-center, cortex and medulla polygons
  (`fig_2_gex/01_build_objects/inputs/`). Figures 3, 4 and 5 read them from there.
- The READMEs and the `SOFTWARE_VERSIONS.md` files.

## How to run

1. **Install SIRUP.** Clone `https://github.com/hoehnlab/SIRUP.git` and check out
   tag `v1.0.0` (see `SIRUP_VERSION.txt`).
2. **Install the other software.** Use R 4.5.x with the packages in the
   `SOFTWARE_VERSIONS.md` files. Also install pRESTO, vsearch, IgBLAST and MUSCLE.
   The Python steps need scanpy and cell2location.
3. **Get the datasets and point to them.** Download them from GEO and Zenodo (released at publication). Put them in one folder with the sub-folder names in `RAW_DATA_LAYOUT.md`.
   Set `RAW_DATA_DIR` to that folder in `config.sh`. Each `run.sh` lists every missing path before it submits a job.
4. **Edit `config.sh`.** Set `SIRUP_PATH`, the Slurm account and partition (and the GPU partition for Figure 2), and the
   software paths.
5. **Check the plan.** `DRY_RUN=1 bash fig_4_bcr/run.sh` prints every job and its dependencies and submits nothing.
6. **Run.** `bash fig_4_bcr/run.sh`. Job IDs go to `logs/submitted_jobs.txt`. Finished steps are recorded in `.done/`.

Options (environment variables, for every `run.sh`):

| Variable | Effect |
|---|---|
| `DRY_RUN=1` | Print the jobs. Submit nothing. |
| `SKIP_PREREQ=1` | Do not submit the steps that this figure needs from other folders. Use it when they are built. |
| `SKIP_PREPROCESS=1` | Do not submit the raw-read stage. Put the first-pass IgBLAST tables in `preprocessing_rad/` (see `RAW_DATA_LAYOUT.md`). |
| `RUN_TYCHE=1` | Only for `fig_5_mg/run.sh`. Also run the TyCHE analysis (BEAST, up to 21 days). Off by default. |
| `FORCE=1` | Submit every step again, even when it is done or queued. To rebuild everything, delete `.done/`. |

`.done/` records which steps have finished. If you change a dataset or a script, use `FORCE=1` or delete the
matching file in `.done/`.

## Interdependencies

```
preprocessing_rad -> processing_thymus, processing_tonsil              (AIRR tables for every figure)
fig_2_gex   : processing, fig_2_gex 00_processing, fig_4_bcr 01_clone_building
fig_3_tcr   : processing, fig_2_gex 00_processing (8 original sections), fig_4_bcr steps 01 and 02
fig_4_bcr   : processing, fig_2_gex 00_processing (8 original sections)
fig_5_mg    : processing_thymus, fig_2_gex 00_processing
presto_param_sweep : processing
```

Figure 2 and Figure 4 depend on each other at the object level:
`fig_4_bcr/01_clone_building` reads the Seurat objects from `fig_2_gex/00_processing`, and
`fig_2_gex/01_build_objects` reads the BCR object from `fig_4_bcr/01_clone_building`. The shared steps are in
`lib/steps.sh`.

## TyCHE (Figure 5, panels g to i)

The TyCHE analysis (`fig_5_mg/07_tyche/`) builds a BEAST2 time tree for each clone. The tree job asks for 18 CPUs
and up to 21 days, so it is **off by default**. Turn it on with a flag.

```bash
RUN_TYCHE=1 bash fig_5_mg/run.sh
```

With the flag, `run.sh` runs `export_clones_for_tyche.R` (clone sets), `run_tyche.R` (BEAST trees, `f5_07_trees`)
and `analyze_trees.R` (summaries), and then builds the Figure 5 panels. Without the flag, `run.sh` builds the
Figure 5 panels only when `fig_5_mg/07_tyche/analysis/*_mcc_trees.rds` already exists. Otherwise it skips the panels and says so.
The TyCHE software is listed in `fig_5_mg/07_tyche/SOFTWARE_VERSIONS.md`. It needs a separate R environment (dowser
commit 7406935) and BEAST 2.7.7. Set `BEAST_BIN_DIR` and `TYCHE_RSCRIPT` in `config.sh`.

## Scripts that no `run.sh` runs

- `fig_2_gex/01_build_objects/scripts/select_gc_polygons.R` is the interactive tool that was used to
  draw the germinal-center polygons. It is included so that readers can see how the polygons were made and build their own if wanted.
  The finished polygons are included, and the `run.sh` scripts use them.

## Resource requests

The `RES` table in `lib/common.sh` sets CPUs, memory and time for each job.
The values come from `sacct` (peak memory and run time) of the original runs on the
HPC cluster. Memory is 1.3 times the measured peak. Time is twice
the longest run, with a 30-minute minimum. 
Check the table on your cluster and change it if your hardware differs.

The thymus processing (`processing_thymus`) ran out of memory at 12 GB and
succeeded at 40 GB, so 40 GB is kept. Do not lower it without a test run.
The `run.sh` scripts need bash 4 or later. The Slurm jobs are submitted from the `run.sh` scripts. No other file
contains a Slurm script.
