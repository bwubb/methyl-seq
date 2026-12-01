#!/usr/bin/env bash
# Submit per-chromosome DSS DMR jobs on LPC (LSF).
# Edit QUEUE / MEM / conda as needed.
set -euo pipefail

PHENOTYPE="${PHENOTYPE:-metadata/phenotype.tsv}"
METHYL_DIR="${METHYL_DIR:-results/methylation/methyldackel_snpmasked}"
if [[ ! -d "${METHYL_DIR}" ]] || ! ls "${METHYL_DIR}"/*_CpG*.bedGraph >/dev/null 2>&1; then
  echo "ERROR: need snpmasked bedGraphs in ${METHYL_DIR} (no fallback)" >&2
  exit 1
fi

CONTRAST="${CONTRAST:-case_control}"   # or: mutation
GROUP1="${GROUP1:-Case}"               # or: BRCA1
GROUP2="${GROUP2:-Control}"            # or: BRCA2
OUTDIR="${OUTDIR:-results/dmr/${CONTRAST}_${GROUP1}_vs_${GROUP2}}"
MIN_DEPTH="${MIN_DEPTH:-5}"
MIN_SAMPLES="${MIN_SAMPLES:-8}"
CHROMS="${CHROMS:-1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 X}"
QUEUE="${QUEUE:-}"          # e.g. -q standard
MEM_MB="${MEM_MB:-32000}"
WALL="${WALL:-12:00}"
LOGDIR="${LOGDIR:-logs/dmr}"

mkdir -p "${OUTDIR}" "${LOGDIR}"

echo "methyl-dir=${METHYL_DIR}"
echo "contrast=${CONTRAST} ${GROUP1} vs ${GROUP2}"
echo "outdir=${OUTDIR}"

for chrom in ${CHROMS}; do
  bsub_args=(-J "dmr_${CONTRAST}_${chrom}"
             -o "${LOGDIR}/${CONTRAST}_${GROUP1}_vs_${GROUP2}_chr${chrom}.%J.out"
             -e "${LOGDIR}/${CONTRAST}_${GROUP1}_vs_${GROUP2}_chr${chrom}.%J.err"
             -n 4
             -R "rusage[mem=${MEM_MB}]"
             -W "${WALL}")
  if [[ -n "${QUEUE}" ]]; then
    bsub_args+=(-q "${QUEUE}")
  fi

  bsub "${bsub_args[@]}" \
    "Rscript scripts/dmr/run_dmr_chrom.R \
      --chrom ${chrom} \
      --contrast ${CONTRAST} \
      --group1 ${GROUP1} \
      --group2 ${GROUP2} \
      --methyl-dir ${METHYL_DIR} \
      --phenotype ${PHENOTYPE} \
      --outdir ${OUTDIR} \
      --min-depth ${MIN_DEPTH} \
      --min-samples ${MIN_SAMPLES}"
done

echo "Submitted $(echo ${CHROMS} | wc -w) jobs. Merge later with scripts/dmr/merge_dmr_chroms.sh"
