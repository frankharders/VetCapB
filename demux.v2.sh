#!/usr/bin/env bash
#==============================================================================
# SLURM Dorado Basecalling + Demultiplexing Script
# Project  : NGS-26-DS
# Sample   : various VetCap-B / PBM08127
# Flowcell : 20260608_1236_P2I-00116-B_PBK90042_cd068ddd
# Kit      : EXP-PBC096 (barcodes aan beide uiteinden)
# Platform : PromethION 2i (P2i)
# Model    : SUP (Super High Accuracy)
# Dorado   : v2.0.0 (release 19-02-2026, ONT)
#            https://nanoporetech.com/software/other/dorado
# Auteur   : harde004 (frank.harders@wur.nl)
# Datum    : 2026-06-10
#==============================================================================

#-----------------------------Mail-instellingen--------------------------------
#SBATCH --mail-user=frank.harders@wur.nl
#SBATCH --mail-type=FAIL,END

#-----------------------------Output / error logs------------------------------
#SBATCH --output=/lustre/scratch/WUR/WBVR/harde004/NGS-26-DS-VetCap-B/s1-s28/20260604_1256_P2I-00116-B_PBM08127_3dca3538/dorado-output_%j.txt
#SBATCH --error=/lustre/scratch/WUR/WBVR/harde004/NGS-26-DS-VetCap-B/s1-s28/20260604_1256_P2I-00116-B_PBM08127_3dca3538/dorado-error_%j.txt

#-----------------------------Job-informatie-----------------------------------
#SBATCH --job-name=VetB-demux-GPU
#SBATCH --comment=1600002507

#-----------------------------Resources----------------------------------------
#SBATCH --time=2-0:0:0
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --partition=gpu
#SBATCH --gres=gpu:2
#SBATCH --constraint=A100

#==============================================================================
# Configuratie
#==============================================================================

set -euo pipefail
shopt -s nullglob

## Project ID (voor billing / terugvinden data)
NGS_PROJECT="NGS-26-DS"

## Paden
FLOWCELL_DIR=/lustre/scratch/WUR/WBVR/harde004/NGS-26-DS-VetCap-B/s1-s28/20260604_1256_P2I-00116-B_PBM08127_3dca3538
IN_DIR="${FLOWCELL_DIR}/pod5"
OUT_DIR="${FLOWCELL_DIR}/01_basecalled"

## Dorado binary
DORADO=/home/WUR/harde004/GIT/dorado-2.0.0-linux-x64/bin/dorado

## Basecalling-parameters
MODEL=sup
KIT=SQK-NBD114-96

#==============================================================================
# Validatie voor de start
#==============================================================================

echo "[$(date -Is)] === Dorado basecalling gestart ===" >&2
echo "[$(date -Is)] Project  : ${NGS_PROJECT}" >&2
echo "[$(date -Is)] Input    : ${IN_DIR}" >&2
echo "[$(date -Is)] Output   : ${OUT_DIR}" >&2
echo "[$(date -Is)] Model    : ${MODEL}" >&2
echo "[$(date -Is)] Kit      : ${KIT}" >&2
echo "[$(date -Is)] GPUs     : $(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null | paste -sd, || echo 'onbekend')" >&2
echo "[$(date -Is)] Dorado   : $($DORADO --version 2>&1 | head -1)" >&2

## Controleer of input aanwezig is
POD5_COUNT=$(find "${IN_DIR}" -name "*.pod5" | wc -l)
if [[ "${POD5_COUNT}" -eq 0 ]]; then
    echo "[$(date -Is)] FOUT: geen .pod5 bestanden gevonden in ${IN_DIR}" >&2
    exit 1
fi
echo "[$(date -Is)] POD5-bestanden gevonden: ${POD5_COUNT}" >&2

mkdir -p "${OUT_DIR}"

#==============================================================================
# Dorado basecalling + demultiplexing (gecombineerd, één run)
#
# --device cuda:all        gebruik alle beschikbare A100 GPUs
# --barcode-both-ends      vereist barcode aan 5' én 3' uiteinde (NBD114-96)
# --kit-name               verplicht in dorado >= 0.9 voor barcode-kits
# --emit-fastq             schrijf FASTQ uitvoer (i.p.v. BAM)
# --output-dir             map per barcode (barcode01/, barcode02/, unclassified/)
# sup                      Super High Accuracy model
#==============================================================================

$DORADO basecaller --device cuda:all --kit-name "${KIT}" sup "$IN_DIR"  > "$OUT_DIR"/calls.sup.bam

DORADO_EXIT=$?

#==============================================================================
# Logging na afloop
#==============================================================================

echo "[$(date -Is)] Dorado klaar. Exit code: ${DORADO_EXIT}" >&2

if [[ "${DORADO_EXIT}" -ne 0 ]]; then
    echo "[$(date -Is)] FOUT: Dorado is niet succesvol afgerond." >&2
    exit "${DORADO_EXIT}"
fi

## Reads per barcode
echo "[$(date -Is)] --- Reads per barcode ---" >&2
for fq in "${OUT_DIR}"/**/*.fastq "${OUT_DIR}"/*.fastq; do
    [[ -f "$fq" ]] || continue
    count=$(awk 'NR%4==1' "$fq" | wc -l)
    printf "[$(date -Is)]   %-40s %d reads\n" "$(basename $(dirname $fq))/$(basename $fq)" "${count}" >&2
done

## Schijfgebruik output
echo "[$(date -Is)] Schijfgebruik output: $(du -sh ${OUT_DIR} | cut -f1)" >&2
echo "[$(date -Is)] === Job voltooid ===" >&2
