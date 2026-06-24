#!/usr/bin/env bash
#==============================================================================
# 04 · minimap2 -> PAF  (per-read alignment tegen combined VetCap-B DB, array)
# In : 03_renamed/<S>.<BC>.chopper.fastq.gz  | Uit: 04_align/<S>.<BC>.paf
# Config-gedreven. --array/--comment/--chdir/--mail via submit.sh.
#==============================================================================
#SBATCH --output=logs/slurm_04mm2_%A_%a.out
#SBATCH --error=logs/slurm_04mm2_%A_%a.err
#SBATCH --open-mode=truncate
#SBATCH --job-name=VetB-mm2paf
#SBATCH --time=0-4:0:0
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --partition=main
set -euo pipefail

PIPELINE_DIR="${PIPELINE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
source "${PIPELINE_DIR}/config.sh"
source "${CONDA_SH}"; conda activate "${CONDA_ENV}"
load_samples

mkdir -p "${ALNDIR}" "${LOGDIR}"

[[ -s "${COMBINED_MMI}" ]] || {
    echo "[fout] combined index ontbreekt: ${COMBINED_MMI}"
    echo "  bouw eerst: minimap2 -x map-ont -d ${COMBINED_MMI} <combined.fasta>"
    exit 1; }

line="${SAMPLES[$((SLURM_ARRAY_TASK_ID - 1))]}"
S="$(echo "${line%%,*}" | tr -d '[:space:]')"
BC="$(echo "${line##*,}" | tr -d '[:space:]')"
[[ -z "$S" || -z "$BC" ]] && { echo "geen sample voor task ${SLURM_ARRAY_TASK_ID}"; exit 1; }

exec > "${LOGDIR}/${S}.${BC}.mm2paf.log" 2>&1
THREADS="${SLURM_CPUS_PER_TASK:-16}"
READS="${CLEANDIR}/${S}.${BC}.chopper.fastq.gz"
OUT="${ALNDIR}/${S}.${BC}.paf"
[[ -s "$OUT" ]] && { echo "[skip] ${S} bestaat al"; exit 0; }
[[ -s "$READS" ]] || { echo "[warn] ontbrekende reads ${READS}"; exit 1; }

echo "[run] minimap2 ${S} (${BC}) -> PAF"
minimap2 -x map-ont --secondary=no -t "${THREADS}" "${COMBINED_MMI}" "${READS}" > "${OUT}"
echo "[done] $(wc -l < "${OUT}") alignments"
