#!/usr/bin/env bash
# ═══════════════════════════════════════════════════════════════════════════════
#  config.sh — Projectconfiguratie voor de VetCap-B ONT AMR/virulentie-pipeline
#
#  Pas ALLEEN dit bestand aan per project. Alle scripts lezen hieruit.
#  Betreft ONT (Nanopore) data; reads zijn al gedemultiplext (Dorado).
#
#  Pipeline stappen:
#    03_chopper    → 03_renamed        (QC/lengte-filter, geen crop)
#    04_minimap2   → 04_align          (mapping tegen combined DB → PAF)
#    05_count      → 06_counts         (profiel + read-niveau AMR/VF tabellen)
#    06_report     → 06_report         (geannoteerd profiel + heatmaps + HTML)
#    07_context    → 07_context[_vf]   (flank-extractie → Kraken2 herkomst)
#    08_09 post    → 07_context[_vf]   (viz + rang-resolutie + VFDB-kruischeck)
# ═══════════════════════════════════════════════════════════════════════════════

# ── Project ────────────────────────────────────────────────────────────────────
export PROJECT="NGS-25-ET-VetCap-B"
export WORKDIR="/lustre/scratch/WUR/WBVR/harde004/NGS-25-CN-DZ-EL-ET/NGS-25-ET"
export SAMPLES_FILE="${WORKDIR}/samples.txt"   # CSV: sample,barcode  (1 regel per sample)

# ── Contact ──────────────────────────────────────────────────────────────────--
export EMAIL="frank.harders@wur.nl"
export SBATCH_COMMENT="1600002507"

# ── ONT demux-input ──────────────────────────────────────────────────────────--
export DEMUXDIR="${WORKDIR}/02_demux"
export DEMUX_READSTATE="pass"        # pass | fail | all  (welke reads uit de demux)
# Bestanden worden automatisch gevonden op barcode (uit samples.txt); flowcell-
# prefix en run-suffix hoeven niet ingesteld. Verwacht patroon (gz of plain):
#   ${DEMUXDIR}/*_${DEMUX_READSTATE}_<barcode>_*.fastq[.gz]

# ── Databases ──────────────────────────────────────────────────────────────────
export VETCAP_DB="/lustre/shared/WBVR/DATABASES/VetCap-B/use4analysis"
export COMBINED_MMI="${VETCAP_DB}/custom_vfdb-resfinder.clean.mmi"
export RESFINDER_FA="${VETCAP_DB}/resfinder20260311.fasta"
export CUSTOM_FA="${VETCAP_DB}/custom.fasta"
export RESFINDER_TSV="${VETCAP_DB}/resfinder20260311.tsv"
export VFDB_TSV="${VETCAP_DB}/VFDB.tsv"
export KRAKEN_DB="/lustre/shared/WBVR/DATABASES/kraken2/k2_nt_20250609"

# ── Parameters ───────────────────────────────────────────────────────────────--
export MINQ="10"             # chopper min quality
export MINLEN="100"          # chopper min lengte
export MIN_ID="0.90"         # minimap2/count min identity (matches/blocklen)
export MIN_ALNLEN="150"      # min alignment-blocklengte
export CTX_MIN_QLEN="1000"   # context: min read-lengte voor flank-attributie
export CTX_MIN_FLANK="300"   # context: min flank-lengte
export KRAKEN_CONF="0.1"     # kraken2 confidence

# ── Conda environment ──────────────────────────────────────────────────────────
export CONDA_ENV="VetCapB"   # minimap2, samtools, seqkit, nanoq, chopper, kraken2, pandas
export CONDA_SH="/home/WUR/harde004/miniconda3/etc/profile.d/conda.sh"

# ── Resources (per-job overrides via submit.sh) ─────────────────────────────────
export CTX_AMR_MEM="64G"     # AMR-context: kleine set, --memory-mapping
export CTX_VF_MEM="600G"     # VF-context: grote set, DB in RAM (KRAKEN_MMAP=0)
export ARRAY_THROTTLE="8"    # max gelijktijdige array-tasks

# ═══════════════════════════════════════════════════════════════════════════════
#  Afgeleide waarden — NIET aanpassen
# ═══════════════════════════════════════════════════════════════════════════════
export CLEANDIR="${WORKDIR}/03_renamed"
export ALNDIR="${WORKDIR}/04_align"
export COUNTDIR="${WORKDIR}/06_counts"
export REPORTDIR="${WORKDIR}/06_report"
export CTXDIR_AMR="${WORKDIR}/07_context"
export CTXDIR_VF="${WORKDIR}/07_context_vf"
export LOGDIR="${WORKDIR}/logs"

# Aantal samples
if [ -f "${SAMPLES_FILE}" ]; then
    export N_SAMPLES=$(grep -c . "${SAMPLES_FILE}")
else
    export N_SAMPLES=0
fi

# Helperfunctie: laad samples in een array (regels "sample,barcode")
load_samples() {
    if [ ! -f "${SAMPLES_FILE}" ]; then
        echo "[ERROR] samples.txt niet gevonden: ${SAMPLES_FILE}" >&2
        return 1
    fi
    mapfile -t SAMPLES < <(grep . "${SAMPLES_FILE}")
}