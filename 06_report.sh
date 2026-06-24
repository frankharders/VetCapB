#!/usr/bin/env bash
#==============================================================================
# 06 · annotate + rapport (profiel). Config-gedreven wrapper voor 06_report.py.
#==============================================================================
#SBATCH --output=logs/slurm_06report_%j.out
#SBATCH --error=logs/slurm_06report_%j.err
#SBATCH --open-mode=truncate
#SBATCH --job-name=VetB-06report
#SBATCH --time=0-1:0:0
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --partition=main
set -euo pipefail

PIPELINE_DIR="${PIPELINE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
source "${PIPELINE_DIR}/config.sh"
source "${CONDA_SH}"; conda activate "${CONDA_ENV}"
mkdir -p "${REPORTDIR}" "${LOGDIR}"

python "${PIPELINE_DIR}/06_report.py"
