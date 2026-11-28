#!/usr/bin/env bash
# Settings for the run.sh scripts. The run.sh scripts and the analysis scripts read these settings from the
# environment. Set the values here, or export them in your shell before you run a script.

# The folder that holds this file. Do not change it. All scripts use paths relative to it.
export ANALYSIS_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# --- Datasets -----------------------------------------------------------------------------------------
# The folder that holds all datasets, with the sub-folders listed in RAW_DATA_LAYOUT.md.
# run.sh links raw_data/ to this folder.
export RAW_DATA_DIR="${RAW_DATA_DIR:-}"

# --- SIRUP --------------------------------------------------------------------------------------------
# Path to a clone of https://github.com/hoehnlab/SIRUP.git, checked out at the tag in SIRUP_VERSION.txt.
export SIRUP_PATH="${SIRUP_PATH:-$HOME/SIRUP}"

# --- Slurm --------------------------------------------------------------------------------------------
# Leave a value empty to use the default of your cluster.
export SLURM_ACCOUNT="${SLURM_ACCOUNT:-}"
export SLURM_PARTITION="${SLURM_PARTITION:-}"
# Partition with one GPU. Only cell2location (Figure 2) needs it. Required to run fig_2_gex/run.sh.
export GPU_PARTITION="${GPU_PARTITION:-}"
# Extra sbatch options for every job, for example "--qos=normal".
export SBATCH_EXTRA="${SBATCH_EXTRA:-}"

# --- Software -----------------------------------------------------------------------------------------
# R 4.5.3 with the packages in the SOFTWARE_VERSIONS.md files. Name an R module if your cluster uses modules
# (for example R/4.5.3).
export R_MODULE="${R_MODULE:-}"
# TyCHE (Figure 5, panels g to i). BEAST_BIN_DIR is the bin folder of BEAST 2.7.7 (with the TyCHE 1.0.1 and
# BEAST_CLASSIC 1.6.3 packages). TYCHE_RSCRIPT is the Rscript of an R environment with dowser commit 7406935.
export BEAST_BIN_DIR="${BEAST_BIN_DIR:-}"
export TYCHE_RSCRIPT="${TYCHE_RSCRIPT:-Rscript}"
# Folder with the pRESTO tools (ClusterSets.py, AlignSets.py, ...) and vsearch. Leave empty if they are on PATH.
export PRESTO_BIN_DIR="${PRESTO_BIN_DIR:-}"
# IgBLAST folder (with the internal_data and database folders), and the MUSCLE program.
export IGBLAST_DIR="${IGBLAST_DIR:-$HOME/software/igblast}"
export MUSCLE_EXEC="${MUSCLE_EXEC:-$HOME/software/muscle3.8.31_i86linux64}"
# Python of the environment with cell2location and scanpy.
export PYTHON_BIN="${PYTHON_BIN:-python}"
# Pre-built IgBLAST reference for the Engblom tonsil step (a folder with bin/igblastn, the germline databases and
# manifest.json). Only preprocessing_rad/run.sh uses it.
export ENGBLOM_IGBLAST_REFERENCE="${ENGBLOM_IGBLAST_REFERENCE:-$ANALYSIS_ROOT/raw_data/engblom_igblast_reference}"

# Load R in the submitting shell. The jobs inherit this environment.
if [[ -n "$R_MODULE" ]]; then module load "$R_MODULE"; fi
