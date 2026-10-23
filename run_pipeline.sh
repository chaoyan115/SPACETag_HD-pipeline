#!/bin/bash
#SBATCH --job-name=STagHD_pipeline
#SBATCH --output=snakemake_%j.out
#SBATCH --error=snakemake_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=200G
#SBATCH --time=48:00:00
#
# Usage: sbatch run_pipeline.sh <ABS/path/to/config.yaml> [ABS/path/to/Snakefile]
#   Snakemake runs in the config's folder. SLURM logs go to the submit directory.
#   Snakefile: argument 2, else $SPACETAG_HD_SNAKEFILE, else <submit dir>/Snakefile
#   (sbatch runs a spooled copy of this script, so the Snakefile cannot be found relative to it).
# Environment (snakemake, samtools, preseq, ...; envs/pipeline.yaml), one of:
#   - activate it before sbatch (sbatch passes the environment on), or
#   - set PIPELINE_ENV=<env name or path> to activate it here with micromamba or conda.
# Site tools: set SITE_CONFIG=<yaml> to add a site config (cutadapt, fastqc, qc_python,
#   spaceranger_setup) read before the sample config, so the sample config can override it.
# Extra snakemake options: SNAKEMAKE_EXTRA="..." (e.g. "--rerun-triggers mtime").
# Memory: 200 GB is the largest request (deduplicate); Space Ranger HD itself peaks near 37 GB.
set -euo pipefail

CONFIG="${1:?Usage: sbatch run_pipeline.sh <absolute/path/to/config.yaml> [Snakefile]}"
WORKDIR=$(dirname "$(realpath "$CONFIG")")
SNAKEFILE="${2:-${SPACETAG_HD_SNAKEFILE:-${SLURM_SUBMIT_DIR:-$PWD}/Snakefile}}"
[[ -s "$SNAKEFILE" ]] || { echo "ERROR: Snakefile not found: $SNAKEFILE (pass it or set SPACETAG_HD_SNAKEFILE)" >&2; exit 1; }

if [[ -n "${PIPELINE_ENV:-}" ]]; then
    if command -v micromamba >/dev/null; then
        eval "$(micromamba shell hook --shell bash)"; micromamba activate "$PIPELINE_ENV"
    else
        eval "$(conda shell.bash hook)"; conda activate "$PIPELINE_ENV"
    fi
fi
export PYTHONNOUSERSITE=1
command -v snakemake >/dev/null || { echo "ERROR: snakemake not on PATH; activate the env or set PIPELINE_ENV" >&2; exit 1; }

CONFIGS=()
if [[ -n "${SITE_CONFIG:-}" ]]; then
    [[ -s "$SITE_CONFIG" ]] || { echo "ERROR: SITE_CONFIG not found: $SITE_CONFIG" >&2; exit 1; }
    CONFIGS+=("$(realpath "$SITE_CONFIG")")
fi
CONFIGS+=("$(realpath "$CONFIG")")

echo "--- Environment Check ---"
echo "CONDA_PREFIX: ${CONDA_PREFIX:-none}"
echo "Snakefile:    $SNAKEFILE"
echo "Configs:      ${CONFIGS[*]}"
snakemake --version

cd "$WORKDIR"
snakemake \
    --snakefile "$SNAKEFILE" \
    --configfile "${CONFIGS[@]}" \
    --cores 16 \
    --printshellcmds \
    --rerun-incomplete \
    ${SNAKEMAKE_EXTRA:-}
