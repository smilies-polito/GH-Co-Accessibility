#!/bin/bash
#SBATCH --job-name=gh_adaptability
#SBATCH --partition=serics_gpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12          # used by the Snakemake process itself
#SBATCH --mem=32G                  # memory for the Snakemake orchestrator
#SBATCH --time=48:00:00
#SBATCH --chdir=/home/lmartini/gh-adaptability


# ── Environment ──────────────────────────────────────────────────────────────
set -euo pipefail

# Activate conda/mamba environment that has snakemake installed
# Uncomment and adjust if using conda:
# source "$(conda info --base)/etc/profile.d/conda.sh"
# conda activate snakemake

# ── Snakemake call (inside Apptainer container) ──────────────────────────────
CONTAINER="GH_CIRCE_NEW.sif"

apptainer exec \
    "${CONTAINER}" \
    bash -c "snakemake --unlock && snakemake --cores "${SLURM_CPUS_PER_TASK:-12}""
