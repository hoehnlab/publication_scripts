#!/usr/bin/bash      
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --mem-per-cpu=6gb
#SBATCH --time=21-0
#SBATCH --array=1-3

final_folder=output_7_23_dnapars/sel/
mkdir -p $final_folder

# exit if this line fails
Rscript jf_gc_reentry_dnapars.R sel 7_23_dnapars || exit 1

cp -r /scratch/7_23_dnapars_sel/* $final_folder