#!/usr/bin/env bash
#==============================================================================
# 07 · context: flank-extractie + Kraken2 herkomst. Generiek (AMR of VF).
# submit.sh geeft per tak mee: CONTEXT_INPUT, CONTEXT_OUTDIR, KRAKEN_MMAP, --mem.
#   AMR : KRAKEN_MMAP=1 (--memory-mapping), 64G
#   VF  : KRAKEN_MMAP=0 (DB in RAM),        600G
#==============================================================================
#SBATCH --output=logs/slurm_07context_%j.out
#SBATCH --error=logs/slurm_07context_%j.err
#SBATCH --open-mode=truncate
#SBATCH --job-name=VetB-07context
#SBATCH --time=0-6:0:0
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --partition=main
set -euo pipefail

PIPELINE_DIR="${PIPELINE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
source "${PIPELINE_DIR}/config.sh"
source "${CONDA_SH}"; conda activate "${CONDA_ENV}"
mkdir -p "${LOGDIR}"

export THREADS="${SLURM_CPUS_PER_TASK:-16}"
# CONTEXT_INPUT / CONTEXT_OUTDIR / KRAKEN_MMAP komen via submit.sh (--export);
# fallback = AMR-tak met memory-mapping.
export CONTEXT_INPUT="${CONTEXT_INPUT:-${COUNTDIR}/amr_reads.csv}"
export CONTEXT_OUTDIR="${CONTEXT_OUTDIR:-${CTXDIR_AMR}}"
export KRAKEN_MMAP="${KRAKEN_MMAP:-1}"

python "${PIPELINE_DIR}/07_context.py"
