#!/bin/bash -l
#SBATCH --array=1-400
#SBATCH -t 4:00:00
#SBATCH -N 1
#SBATCH -n 15
#SBATCH --mem=40G
#SBATCH -J gone_re
#SBATCH --output=/scratch/negishi/whemstro/PS_WGS/will/slurm_files/slurm_%x_%A_%a.out
#SBATCH --error=/scratch/negishi/whemstro/PS_WGS/will/slurm_files/slurm_%x_%A_%a.err

module purge
module load biocontainers/default
module load plink
module load r/4.2

parmfile=gone_parmfile_merged.txt
progress=0

current_iter=$((${progress}+${SLURM_ARRAY_TASK_ID}))

Rscript run_GONE.R ${parmfile} $current_iter data/processed/even_GONE_merged_mgc1 data/raw/even_filtered_mgc1.RDS

