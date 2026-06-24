#!/usr/bin/env bash
#==============================================================================
# 08+09 · postprocess context: viz (08) + rang-resolutie/VFDB-check (09).
# submit.sh geeft CONTEXT_DIR mee (07_context of 07_context_vf).
#==============================================================================
#SBATCH --output=logs/slurm_0809post_%j.out
#SBATCH --error=logs/slurm_0809post_%j.err
#SBATCH --open-mode=truncate
#SBATCH --job-name=VetB-0809post
#SBATCH --time=0-1:0:0
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --partition=main
set -euo pipefail

PIPELINE_DIR="${PIPELINE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
source "${PIPELINE_DIR}/config.sh"
source "${CONDA_SH}"; conda activate "${CONDA_ENV}"
mkdir -p "${LOGDIR}"

# CONTEXT_DIR komt via submit.sh (--export); fallback = AMR-context.
export CONTEXT_DIR="${CONTEXT_DIR:-${CTXDIR_AMR}}"

python "${PIPELINE_DIR}/08_viz.py"
python "${PIPELINE_DIR}/09_resolve.py"
