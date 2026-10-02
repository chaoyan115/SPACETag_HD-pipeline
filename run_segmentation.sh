#!/bin/bash
#SBATCH --job-name=STagHD_nucseg
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=4
#SBATCH --mem=150G
#SBATCH --time=04:00:00
#SBATCH --no-requeue
#SBATCH --output=logs/nucseg_%j.out
#SBATCH --error=logs/nucseg_%j.err
#
# Nucleus segmentation (MOUSE BRAIN preset) on a GPU node. Run this BEFORE run_pipeline.sh when the
# config has `segment: true`; the main pipeline then finds the mask and image already made.
#
# Usage: sbatch --chdir=<sample_dir> run_segmentation.sh <ABS/path/to/config.yaml> [ABS/path/to/Snakefile]
# Memory: a 24,064 x 27,648 px image peaked at 81 GB and failed at 64 GB, hence 150 GB.
set -euo pipefail

CONFIG="${1:?Usage: sbatch --chdir=<sample_dir> run_segmentation.sh <absolute/path/to/config.yaml> [Snakefile]}"
WORKDIR=$(dirname "$(realpath "$CONFIG")")
SNAKEFILE="${2:-${SPACETAG_HD_SNAKEFILE:-/gpfs/commons/home/cyan/scripts/SPACETag_HD-pipeline/Snakefile}}"
[[ -s "$SNAKEFILE" ]] || { echo "ERROR: Snakefile not found: $SNAKEFILE" >&2; exit 1; }

export MAMBA_EXE='/gpfs/commons/home/cyan/.local/bin/micromamba'
export MAMBA_ROOT_PREFIX='/gpfs/commons/home/cyan/miniconda3'
eval "$($MAMBA_EXE shell hook --shell bash)"
micromamba activate /gpfs/commons/home/cyan/miniconda3/envs/spacetag_hd_analysis
export PYTHONNOUSERSITE=1

cd "$WORKDIR"
mkdir -p logs
snakemake \
    --snakefile "$SNAKEFILE" \
    --configfile "$CONFIG" \
    --cores 4 \
    --printshellcmds \
    --rerun-incomplete \
    segment_nuclei_mouse_brain
