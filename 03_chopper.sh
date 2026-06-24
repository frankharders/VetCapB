#!/usr/bin/env bash
#==============================================================================
# 03 · chopper QC-/lengtefilter (ONT, array — 1 sample/task)
# GEEN crop: reads zijn kort (~400 bp), minimap2 soft-clipt de adapter-uiteindes.
# Config-gedreven: leest config.sh. --array/--comment/--chdir/--mail via submit.sh.
#==============================================================================
#SBATCH --output=logs/slurm_03chopper_%A_%a.out
#SBATCH --error=logs/slurm_03chopper_%A_%a.err
#SBATCH --open-mode=truncate
#SBATCH --job-name=VetB-chopper
#SBATCH --time=0-1:0:0
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --partition=main
set -euo pipefail

PIPELINE_DIR="${PIPELINE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
source "${PIPELINE_DIR}/config.sh"
source "${CONDA_SH}"; conda activate "${CONDA_ENV}"
load_samples

mkdir -p "${CLEANDIR}" "${LOGDIR}"

line="${SAMPLES[$((SLURM_ARRAY_TASK_ID - 1))]}"
S="$(echo "${line%%,*}" | tr -d '[:space:]')"
BC="$(echo "${line##*,}" | tr -d '[:space:]')"
[[ -z "$S" || -z "$BC" ]] && { echo "geen sample voor task ${SLURM_ARRAY_TASK_ID}"; exit 1; }

exec > "${LOGDIR}/${S}.${BC}.chopper.log" 2>&1
THREADS="${SLURM_CPUS_PER_TASK:-4}"
OUT="${CLEANDIR}/${S}.${BC}.chopper.fastq.gz"
[[ -s "$OUT" ]] && { echo "[skip] ${S} (${BC}) bestaat al"; exit 0; }

# Recursief zoeken onder DEMUXDIR (Dorado/MinKNOW zet de fastq's in geneste
# per-barcode submappen; diepte/namen verschillen per run). Barcode geankerd
# tussen / _ . zodat barcode41 != barcode411. Read-state filtert op het pad.
RS="${DEMUX_READSTATE:-pass}"
case "${RS}" in
    all)  state_filter() { cat; } ;;
    fail) state_filter() { grep -E '(_fail_|/fail/)'; } ;;
    *)    state_filter() { grep -Ev '(_fail_|/fail/|unclassified)'; } ;;
esac
mapfile -t FQS < <(
    find -L "${DEMUXDIR}" -type f \( -name '*.fastq' -o -name '*.fastq.gz' \) 2>/dev/null \
    | grep -E "(^|[/_])${BC}([_./]|$)" \
    | state_filter \
    | sort
)
(( ${#FQS[@]} == 0 )) && { echo "[warn] geen fastq(.gz) voor ${BC} (${S}) onder ${DEMUXDIR}"; exit 1; }

echo "[run] chopper ${S} (${BC}): geen crop, q>=${MINQ} len>=${MINLEN}, ${#FQS[@]} bestand(en)"
zcat -f "${FQS[@]}" \
  | chopper -q "${MINQ}" -l "${MINLEN}" --threads "${THREADS}" \
  | gzip > "$OUT"
echo "[done] ${S}: $(zcat "$OUT" | wc -l | awk '{print $1/4}') reads over"