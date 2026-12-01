#!/usr/bin/env bash
# Concatenate per-chrom DSS outputs after all bsub jobs finish.
set -euo pipefail
OUTDIR="${1:?usage: bash scripts/dmr/merge_dmr_chroms.sh results/dmr/case_control_Case_vs_Control}"

shopt -s nullglob
dmls=("${OUTDIR}"/dml_sig_*.tsv)
dmrs=("${OUTDIR}"/dmr_*.tsv)

if ((${#dmls[@]})); then
  head -n 1 "${dmls[0]}" > "${OUTDIR}/dml_significant.tsv"
  for f in "${dmls[@]}"; do
    tail -n +2 "$f" >> "${OUTDIR}/dml_significant.tsv"
  done
  echo "Wrote ${OUTDIR}/dml_significant.tsv"
fi

if ((${#dmrs[@]})); then
  head -n 1 "${dmrs[0]}" > "${OUTDIR}/dmr.tsv"
  for f in "${dmrs[@]}"; do
    # empty chrom stubs may be header-only or empty
    [[ -s "$f" ]] || continue
    if [[ $(wc -l < "$f") -le 1 ]]; then continue; fi
    if head -n 1 "$f" | grep -q $'\t'; then
      tail -n +2 "$f" >> "${OUTDIR}/dmr.tsv"
    else
      cat "$f" >> "${OUTDIR}/dmr.tsv"
    fi
  done
  echo "Wrote ${OUTDIR}/dmr.tsv"
fi
