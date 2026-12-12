#!/bin/bash
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G

# Description:
# bash script to run snakemake pipeline on cluster

# Author:
# Caleb Carr

# Parameters:
# N/A 

# stop on errors
set -e

# Signal that snakemake is running
echo "Running snakemake..."

# Run the main analysis on `slurm` cluster
snakemake \
    --cores "${SLURM_CPUS_PER_TASK:-16}" \
    --use-conda \
    --conda-frontend conda \
    --latency-wait 60 \
    --restart-times 2

# Signal that snakemake has complete
echo "Run of snakemake complete."