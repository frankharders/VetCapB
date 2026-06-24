#!/usr/bin/env bash
# ═══════════════════════════════════════════════════════════════════════════════
#  submit.sh — Volledige VetCap-B ONT pipeline in één commando
#
#  Gebruik:
#    bash submit.sh
#
#  Start de hele keten met SLURM dependencies. Elke stap wacht automatisch
#  op de vorige. Eén keer draaien, klaar.
#
#  Keten:
#    03 chopper ──> 04 minimap2 ──> 05 count ─┬─> 06 report
#                                             ├─> 07 context AMR ──> 08+09 post (AMR)
#                                             └─> 07 context VF  ──> 08+09 post (VF)
#
#  De AMR- en VF-tak draaien hetzelfde 07_context.sh, maar met verschillende
#  input/outdir en geheugen: AMR via --memory-mapping (64G), VF met de DB in
#  RAM (KRAKEN_MMAP=0, 600G). Dat wordt hier als per-job override meegegeven.
# ═══════════════════════════════════════════════════════════════════════════════

SCRIPTDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPTDIR}/config.sh"

# Echte pipeline-map doorgeven aan de jobs: sbatch kopieert het script naar een
# spool-map, dus de jobs kunnen hun eigen locatie (en config.sh) niet zelf vinden.
# Reist mee via sbatch --export=ALL (default).
export PIPELINE_DIR="${SCRIPTDIR}"

mkdir -p "${LOGDIR}"

# ── Pre-flight: conda-env activeren + tools checken ─────────────────────────────
#  De jobs activeren VetCapB zelf op hun rekennode; dit is een fail-fast-check
#  zodat een kapotte/incomplete env hier stopt i.p.v. in alle array-tasks.
source "${CONDA_SH}"
if ! conda activate "${CONDA_ENV}" 2>/dev/null; then
    echo "[ERROR] kon conda-env '${CONDA_ENV}' niet activeren via ${CONDA_SH}"
    echo "        bouwen: mamba create -y -n ${CONDA_ENV} -c conda-forge -c bioconda \\"
    echo "                python=3.12 pandas numpy matplotlib minimap2=2.31 samtools=1.23 seqkit nanoq chopper kraken2"
    exit 1
fi
_missing=0
for _t in chopper minimap2 kraken2 seqkit samtools python; do
    command -v "${_t}" >/dev/null 2>&1 || { echo "[ERROR] ontbreekt in ${CONDA_ENV}: ${_t}"; _missing=1; }
done
[ "${_missing}" -eq 0 ] || { echo "[ERROR] env '${CONDA_ENV}' incompleet — los eerst op, dan opnieuw."; exit 1; }
echo "[ok] conda-env ${CONDA_ENV} actief en compleet"

if [ "${N_SAMPLES}" -eq 0 ]; then
    echo "[ERROR] Geen samples gevonden in ${SAMPLES_FILE}"
    exit 1
fi

ARRAY="1-${N_SAMPLES}%${ARRAY_THROTTLE}"

echo "════════════════════════════════════════════════════════"
echo "  ${PROJECT} — VetCap-B ONT pipeline (volledige keten)"
echo "  Workdir : ${WORKDIR}"
echo "  Samples : ${N_SAMPLES}  (ONT, gedemultiplext)"
echo "════════════════════════════════════════════════════════"

# ── Generieke submitter ─────────────────────────────────────────────────────────
#  submit_env <script> <dep_jobid> <exports> <mem> <array>
#    exports : extra env-vars "A=x,B=y" (leeg = niets)
#    mem     : --mem override (leeg = uit script)
#    array   : "${ARRAY}" voor array-jobs, leeg voor single
submit_env() {
    local script="$1" dep="$2" exports="$3" mem="$4" array="$5"
    local args=( --parsable --chdir="${WORKDIR}" --comment="${SBATCH_COMMENT}"
                 --mail-user="${EMAIL}" --mail-type=END,FAIL )
    [ -n "${dep}" ]     && args+=( --dependency=afterok:"${dep}" )
    [ -n "${array}" ]   && args+=( --array="${array}" )
    [ -n "${mem}" ]     && args+=( --mem="${mem}" )
    [ -n "${exports}" ] && args+=( --export="ALL,${exports}" )
    sbatch "${args[@]}" "${SCRIPTDIR}/${script}"
}

# ── De keten ──────────────────────────────────────────────────────────────────
J03=$(submit_env 03_chopper.sh  ""      ""  ""  "${ARRAY}")
echo "[03] chopper        → ${J03}"

J04=$(submit_env 04_minimap2.sh "${J03}" ""  ""  "${ARRAY}")
echo "[04] minimap2       → ${J04}  (na 03)"

J05=$(submit_env 05_count.sh    "${J04}" ""  ""  "")
echo "[05] count          → ${J05}  (na 04)"

# ── Tak 1: profiel-rapport ──
J06=$(submit_env 06_report.sh   "${J05}" ""  ""  "")
echo "[06] report         → ${J06}  (na 05)"

# ── Tak 2: AMR-herkomst (kleine set, memory-mapping) ──
JCA=$(submit_env 07_context.sh  "${J05}" \
      "CONTEXT_INPUT=${COUNTDIR}/amr_reads.csv,CONTEXT_OUTDIR=${CTXDIR_AMR},KRAKEN_MMAP=1" \
      "${CTX_AMR_MEM}" "")
echo "[07] context AMR    → ${JCA}  (na 05, mmap, ${CTX_AMR_MEM})"

JPA=$(submit_env 08_09_post.sh  "${JCA}" "CONTEXT_DIR=${CTXDIR_AMR}" ""  "")
echo "[08+09] post AMR    → ${JPA}  (na 07-AMR)"

# ── Tak 3: VF-herkomst (grote set, DB in RAM) ──
JCV=$(submit_env 07_context.sh  "${J05}" \
      "CONTEXT_INPUT=${COUNTDIR}/vf_reads.csv,CONTEXT_OUTDIR=${CTXDIR_VF},KRAKEN_MMAP=0" \
      "${CTX_VF_MEM}" "")
echo "[07] context VF     → ${JCV}  (na 05, in-RAM, ${CTX_VF_MEM})"

JPV=$(submit_env 08_09_post.sh  "${JCV}" "CONTEXT_DIR=${CTXDIR_VF}" ""  "")
echo "[08+09] post VF     → ${JPV}  (na 07-VF)"

echo "════════════════════════════════════════════════════════"
echo " Volledige keten ingediend. Monitor: squeue --me"
echo " Logs: ${LOGDIR}/"
echo "════════════════════════════════════════════════════════"