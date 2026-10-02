#!/bin/bash
#SBATCH --job-name=STagHD_pipeline
#SBATCH --output=logs/snakemake_%j.out
#SBATCH --error=logs/snakemake_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=256G
#SBATCH --time=48:00:00
#
# Usage: sbatch --chdir=<sample_dir> run_pipeline.sh <ABS/path/to/config.yaml> [ABS/path/to/Snakefile]
# The Snakefile defaults to $SPACETAG_HD_SNAKEFILE, then to the repository checkout on the NYGC cluster.
# (sbatch runs a spooled copy of this script, so the Snakefile cannot be found relative to it.)
set -euo pipefail

CONFIG="${1:?Usage: sbatch --chdir=<sample_dir> run_pipeline.sh <absolute/path/to/config.yaml> [Snakefile]}"
WORKDIR=$(dirname "$(realpath "$CONFIG")")
SNAKEFILE="${2:-${SPACETAG_HD_SNAKEFILE:-/gpfs/commons/home/cyan/scripts/SPACETag_HD-pipeline/Snakefile}}"
[[ -s "$SNAKEFILE" ]] || { echo "ERROR: Snakefile not found: $SNAKEFILE" >&2; exit 1; }

export MAMBA_EXE='/gpfs/commons/home/cyan/.local/bin/micromamba'
export MAMBA_ROOT_PREFIX='/gpfs/commons/home/cyan/miniconda3'
eval "$($MAMBA_EXE shell hook --shell bash)"
micromamba activate /gpfs/commons/home/cyan/miniconda3/envs/spacetag_hd_analysis
export PYTHONNOUSERSITE=1

echo "--- Environment Check ---"
echo "CONDA_PREFIX: $CONDA_PREFIX"
echo "Snakefile:    $SNAKEFILE"
which snakemake
snakemake --version

cd "$WORKDIR"
mkdir -p logs

snakemake \
    --snakefile "$SNAKEFILE" \
    --configfile "$CONFIG" \
    --cores 16 \
    --printshellcmds \
    --rerun-incomplete
