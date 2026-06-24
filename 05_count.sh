#!/usr/bin/env bash
#==============================================================================
# 05 · count: PAF -> profiel + read-niveau AMR/VF tabellen
# Config-gedreven wrapper voor 05_count.py. --comment/--chdir/--mail via submit.sh.
#==============================================================================
#SBATCH --output=logs/slurm_05count_%j.out
#SBATCH --error=logs/slurm_05count_%j.err
#SBATCH --open-mode=truncate
#SBATCH --job-name=VetB-05count
#SBATCH --time=0-4:0:0
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=96G
#SBATCH --partition=main
set -euo pipefail

PIPELINE_DIR="${PIPELINE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
source "${PIPELINE_DIR}/config.sh"
source "${CONDA_SH}"; conda activate "${CONDA_ENV}"
mkdir -p "${COUNTDIR}" "${LOGDIR}"

python "${PIPELINE_DIR}/05_count.py"
