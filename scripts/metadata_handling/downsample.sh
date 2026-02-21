#!/bin/bash -l
#SBATCH --mem=4G
#SBATCH -t 1:00:00
#SBATCH -J downsample
#SBATCH --partition=amilan,csu
#SBATCH --array=1-285
#SBATCH --output=./slurm_downsample_%A_%a.out
#SBATCH --error=./slurm_downsample_%A_%a.err

module load mambaforge
module load samtools
mamba activate R


Rscript downsample.R $SLURM_ARRAY_TASK_ID
