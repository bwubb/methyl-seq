#!/usr/bin/env bash
# Full cohort QC tables from a finished Nextflow outdir. No pipeline re-run.
#
# Usage (project root):
#   bash scripts/make_cohort_qc_report.sh
#   bash scripts/make_cohort_qc_report.sh samples.tsv results
set -euo pipefail

SAMPLES="${1:-samples.tsv}"
OUTDIR="${2:-results}"
FINAL="${OUTDIR}/final"
QC_ALIGN="${OUTDIR}/aligned/qc"
METHYL="${OUTDIR}/methylation/methyldackel"
TRIMMED="${OUTDIR}/trimmed"
TRACE="${OUTDIR}/pipeline_info/execution_trace.txt"

# Tunable gates. Spike-in: LAMBDA low good, pUC19 high good.
# Collaborator guide: Lambda < 5%, pUC19 > 80%.
LAMBDA_WARN="${LAMBDA_WARN:-2.0}"
LAMBDA_FAIL="${LAMBDA_FAIL:-5.0}"
PUC19_WARN="${PUC19_WARN:-90.0}"
PUC19_FAIL="${PUC19_FAIL:-80.0}"
MAP_WARN="${MAP_WARN:-95.0}"
MAP_FAIL="${MAP_FAIL:-90.0}"
DUP_WARN="${DUP_WARN:-40.0}"
DUP_FAIL="${DUP_FAIL:-60.0}"
# Soft warn if spike-in mean depth >> genome (over-spiked)
SPIKE_COV_RATIO_WARN="${SPIKE_COV_RATIO_WARN:-5.0}"

mkdir -p "${FINAL}"

STATUS_TSV="${FINAL}/samples_status.tsv"
SPIKEIN_TSV="${FINAL}/spikein_summary.tsv"
SPIKECOV_TSV="${FINAL}/spikein_coverage.tsv"
TRIM_TSV="${FINAL}/trim_metrics.tsv"
ALIGN_TSV="${FINAL}/align_stats.tsv"
MASTER_TSV="${FINAL}/cohort_qc_report.tsv"
THRESH_TSV="${FINAL}/qc_thresholds.tsv"
FAIL_TSV="${FINAL}/pipeline_failures.tsv"
README="${FINAL}/README.txt"

# Do not ship these to lab (legacy / debug noise)
rm -f "${FINAL}/bsconv_summary.tsv" "${FINAL}/sample_metrics.tsv"

tmp="$(mktemp -d)"
trap 'rm -rf "${tmp}"' EXIT

: > "${tmp}/failed.tsv"
if [[ -f "${TRACE}" ]]; then
    awk -F'\t' 'NR>1 && $5=="FAILED" {
        name=$4
        sample=name
        sub(/^[^()]*\(/, "", sample)
        sub(/\).*$/, "", sample)
        if (sample==name) sample=""
        printf "%s\t%s\t%s\t%s\n", sample, name, $6, $2
    }' "${TRACE}" > "${tmp}/failed.tsv" || true
fi

# sample, fastq_1 (for trim report name lookup)
tail -n +2 "${SAMPLES}" | awk 'NF>=1 && $1!="" && $1!="sample" {print $1"\t"$2}' > "${tmp}/samples.txt"

n_trim_reports=0
if [[ -d "${TRIMMED}" ]]; then
    n_trim_reports=$(find "${TRIMMED}" -type f -name '*trimming_report.txt' 2>/dev/null | wc -l | tr -d ' ')
fi
echo "Trim report dir: ${TRIMMED} (${n_trim_reports} *trimming_report.txt files)"
if [[ "${n_trim_reports}" -eq 0 ]]; then
    echo "ERROR: no TrimGalore *trimming_report.txt under ${TRIMMED}" >&2
    echo "       trim_metrics will be NA. Copy results/trimmed/ reports, then re-run." >&2
fi

trim_ok=0
trim_na=0

printf 'sample\tstatus\treason\tcpg_bedgraph\n' > "${STATUS_TSV}"
printf 'sample\tcontig\tmethylated_calls\tunmethylated_calls\ttotal_calls\tpct_methylated\n' > "${SPIKEIN_TSV}"
printf 'sample\tgenome_cpg_sites\tgenome_mean_depth\tpUC19_cpg_sites\tpUC19_mean_depth\tpUC19_vs_genome_depth_ratio\tLAMBDA_cpg_sites\tLAMBDA_mean_depth\tLAMBDA_vs_genome_depth_ratio\tspikein_call_fraction\n' > "${SPIKECOV_TSV}"
printf 'sample\tr1_processed\tr2_processed\tr1_passing\tr2_passing\tpct_pairs_passing\n' > "${TRIM_TSV}"
printf 'sample\traw_total_sequences\treads_mapped\tmapped_pct\treads_duplicated\tdup_pct\treads_MQ0\tmq0_pct\tinsert_avg\tinsert_stddev\terror_rate\n' > "${ALIGN_TSV}"
printf 'sample\tstatus\tqc_flag\tqc_notes\traw_total_sequences\tmapped_pct\tdup_pct\tinsert_avg\tpct_pairs_passing_trim\tpUC19_pct_methylated\tLAMBDA_pct_methylated\tgenome_mean_depth\tpUC19_mean_depth\tpUC19_vs_genome_depth_ratio\tLAMBDA_mean_depth\tLAMBDA_vs_genome_depth_ratio\tspikein_call_fraction\tcpg_sites\n' > "${MASTER_TSV}"
printf 'sample\tfailed_process\texit_code\tnextflow_workdir\n' > "${FAIL_TSV}"

printf 'metric\twarn\tfail\tdirection\n' > "${THRESH_TSV}"
printf 'LAMBDA_pct_methylated\t%s\t%s\tlower_is_better\n' "${LAMBDA_WARN}" "${LAMBDA_FAIL}" >> "${THRESH_TSV}"
printf 'pUC19_pct_methylated\t%s\t%s\thigher_is_better\n' "${PUC19_WARN}" "${PUC19_FAIL}" >> "${THRESH_TSV}"
printf 'mapped_pct\t%s\t%s\thigher_is_better\n' "${MAP_WARN}" "${MAP_FAIL}" >> "${THRESH_TSV}"
printf 'dup_pct\t%s\t%s\tlower_is_better\n' "${DUP_WARN}" "${DUP_FAIL}" >> "${THRESH_TSV}"
printf 'spikein_vs_genome_depth_ratio\t%s\t\thigher_ratio_means_more_spikein\n' "${SPIKE_COV_RATIO_WARN}" >> "${THRESH_TSV}"

pct() {
    awk -v n="$1" -v d="$2" 'BEGIN{
        if (d+0>0 && n ~ /^[0-9.]+$/ && d ~ /^[0-9.]+$/) printf "%.2f", 100*n/d
        else print "NA"
    }'
}

spike_pct() {
    local f="$1" contig="$2"
    if [[ -f "$f" ]]; then
        awk -F'\t' -v c="$contig" 'NR>1 && $1==c {print $5; exit}' "$f"
    fi
}

# Genome vs spike-in CpG coverage from MethylDackel bedGraph
# (chrom start end pct meth unmeth). Coverage per site = meth+unmeth.
# Prints:
# genome_sites genome_mean pUC_sites pUC_mean pUC_ratio
# LAMBDA_sites LAMBDA_mean LAMBDA_ratio spikein_call_fraction
parse_cpg_coverage() {
    local f="$1"
    if [[ ! -f "$f" ]]; then
        printf 'NA\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tNA'
        return
    fi
    awk '
        $1 ~ /^#/ || $1=="track" || $1=="browser" || $1=="chrom" {next}
        NF>=6 {
            meth=$5+0; un=$6+0; cov=meth+un
            if (cov<=0) next
            if ($1=="pUC19") { pn++; pd+=cov; pt+=cov }
            else if ($1=="LAMBDA") { ln++; ld+=cov; pt+=cov }
            else { gn++; gd+=cov; gt+=cov }
        }
        END {
            gmean=(gn>0)?gd/gn:0
            pmean=(pn>0)?pd/pn:"NA"
            lmean=(ln>0)?ld/ln:"NA"
            pratio="NA"; lratio="NA"
            if (gn>0 && gmean>0 && pmean!="NA") pratio=sprintf("%.3f", pmean/gmean)
            if (gn>0 && gmean>0 && lmean!="NA") lratio=sprintf("%.3f", lmean/gmean)
            if (pn>0) pmean=sprintf("%.2f", pmean)
            if (ln>0) lmean=sprintf("%.2f", lmean)
            frac="NA"
            if (gt+pt>0) frac=sprintf("%.6f", pt/(gt+pt))
            if (gn>0) printf "%d\t%.2f\t%d\t%s\t%s\t%d\t%s\t%s\t%s", gn, gmean, pn, pmean, pratio, ln, lmean, lratio, frac
            else printf "0\tNA\t%d\t%s\t%s\t%d\t%s\t%s\t%s", pn, pmean, pratio, ln, lmean, lratio, frac
        }
    ' "$f"
}

# Resolve TrimGalore report for a sample (basename or original FASTQ name).
find_trim_report() {
    local sample="$1"
    local fq1="${2:-}"
    local f=""
    if [[ -d "${TRIMMED}" ]]; then
        f=$(ls "${TRIMMED}/${sample}"*trimming_report.txt 2>/dev/null | head -1 || true)
        if [[ -z "${f}" && -n "${fq1}" ]]; then
            local base
            base=$(basename "${fq1}")
            f=$(ls "${TRIMMED}/${base}"*_trimming_report.txt "${TRIMMED}/${base}_trimming_report.txt" 2>/dev/null | head -1 || true)
        fi
        if [[ -z "${f}" ]]; then
            f=$(find "${TRIMMED}" -maxdepth 2 -type f -name '*trimming_report.txt' 2>/dev/null \
                | awk -v s="${sample}" 'index($0,"/" s "_") || index($0,"/" s ".") {print; exit}')
        fi
    fi
    printf '%s' "${f}"
}

parse_trim_file() {
    local f="$1"
    if [[ -z "${f}" || ! -f "${f}" ]]; then
        printf 'NA\tNA\tNA\tNA\tNA'
        return 1
    fi
    awk '
        BEGIN { p1=p2=w1=w2="NA" }
        /Total reads processed:/ {
            gsub(/,/, "", $4); if (p1=="NA") p1=$4; else p2=$4
        }
        /Reads written \(passing filters\):/ {
            gsub(/,/, "", $5); if (w1=="NA") w1=$5; else w2=$5
        }
        END {
            pct="NA"
            if (p1 ~ /^[0-9]+$/ && w1 ~ /^[0-9]+$/ && p1+0>0)
                pct=sprintf("%.2f", 100*(w1+0)/(p1+0))
            printf "%s\t%s\t%s\t%s\t%s", p1, p2, w1, w2, pct
        }
    ' "${f}"
}

# Prefer flagstat % when present; else compute from samtools stats counts
parse_align() {
    local stats="$1" flag="$2"
    local raw=NA map=NA dup=NA mq0=NA ins=NA sd=NA err=NA
    local mapped_pct=NA dup_pct=NA mq0_pct=NA

    if [[ -f "$stats" ]]; then
        raw=$(awk -F'\t' '$1=="SN" && $2 ~ /raw total sequences/{print $3; exit}' "$stats")
        map=$(awk -F'\t' '$1=="SN" && $2 ~ /^reads mapped:/{print $3; exit}' "$stats")
        dup=$(awk -F'\t' '$1=="SN" && $2 ~ /reads duplicated/{print $3; exit}' "$stats")
        mq0=$(awk -F'\t' '$1=="SN" && $2 ~ /reads MQ0/{print $3; exit}' "$stats")
        ins=$(awk -F'\t' '$1=="SN" && $2 ~ /insert size average/{print $3; exit}' "$stats")
        sd=$(awk -F'\t' '$1=="SN" && $2 ~ /insert size standard deviation/{print $3; exit}' "$stats")
        err=$(awk -F'\t' '$1=="SN" && $2 ~ /error rate/{print $3; exit}' "$stats")
        raw="${raw:-NA}"; map="${map:-NA}"; dup="${dup:-NA}"; mq0="${mq0:-NA}"
        ins="${ins:-NA}"; sd="${sd:-NA}"; err="${err:-NA}"
        mapped_pct=$(pct "${map}" "${raw}")
        dup_pct=$(pct "${dup}" "${raw}")
        mq0_pct=$(pct "${mq0}" "${raw}")
    fi

    if [[ -f "$flag" ]]; then
        local f_map_pct f_dup_pct f_total f_dups
        f_map_pct=$(awk '/ mapped \(/ && match($0,/\(([0-9.]+)%/){print substr($0,RSTART+1,RLENGTH-2); exit}' "$flag")
        f_total=$(awk '/in total/{print $1; exit}' "$flag")
        f_dups=$(awk '/duplicates/{print $1; exit}' "$flag")
        [[ -n "${f_map_pct}" ]] && mapped_pct="${f_map_pct}"
        if [[ "${f_total}" =~ ^[0-9]+$ && "${f_dups}" =~ ^[0-9]+$ && "${f_total}" -gt 0 ]]; then
            f_dup_pct=$(pct "${f_dups}" "${f_total}")
            dup_pct="${f_dup_pct}"
        fi
    fi

    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s' \
        "${raw}" "${map}" "${mapped_pct}" "${dup}" "${dup_pct}" \
        "${mq0}" "${mq0_pct}" "${ins}" "${sd}" "${err}"
}

gate_low() {
    local v="$1" w="$2" f="$3" name="$4"
    if [[ ! "${v}" =~ ^[0-9.]+$ ]]; then echo ""; return; fi
    awk -v v="$v" -v w="$w" -v f="$f" -v n="$name" 'BEGIN{
        if (v+0 >= f+0) print n"=FAIL(" v ")"
        else if (v+0 >= w+0) print n"=WARN(" v ")"
        else print ""
    }'
}

gate_high() {
    local v="$1" w="$2" f="$3" name="$4"
    if [[ ! "${v}" =~ ^[0-9.]+$ ]]; then echo ""; return; fi
    awk -v v="$v" -v w="$w" -v f="$f" -v n="$name" 'BEGIN{
        if (v+0 <= f+0) print n"=FAIL(" v ")"
        else if (v+0 <= w+0) print n"=WARN(" v ")"
        else print ""
    }'
}

worst_flag() {
    local notes="$1"
    if echo "$notes" | grep -q FAIL; then echo FAIL
    elif echo "$notes" | grep -q WARN; then echo WARN
    else echo PASS
    fi
}

while IFS=$'\t' read -r sample fq1; do
    [[ -z "${sample}" ]] && continue

    cpg="${METHYL}/${sample}_CpG.bedGraph"
    spike="${METHYL}/${sample}.spikein_methylation.tsv"
    flag="${QC_ALIGN}/${sample}.flagstat.txt"
    stats="${QC_ALIGN}/${sample}.stats.txt"

    failed_line="$(awk -F'\t' -v s="${sample}" '$1==s {print; exit}' "${tmp}/failed.tsv" || true)"
    stage=""; exitc=""; hash=""; reason=""

    if [[ -f "${cpg}" ]]; then
        status="OK"
        reason="completed"
    elif [[ -n "${failed_line}" ]]; then
        status="FAILED"
        stage=$(printf '%s\n' "${failed_line}" | cut -f2)
        exitc=$(printf '%s\n' "${failed_line}" | cut -f3)
        hash=$(printf '%s\n' "${failed_line}" | cut -f4)
        reason="pipeline process failed: ${stage}"
        printf '%s\t%s\t%s\t%s\n' "${sample}" "${stage}" "${exitc}" "${hash}" >> "${FAIL_TSV}"
    else
        status="MISSING"
        reason="no methylation output"
    fi

    printf '%s\t%s\t%s\t%s\n' \
        "${sample}" "${status}" "${reason}" "$([[ -f "${cpg}" ]] && echo yes || echo no)" \
        >> "${STATUS_TSV}"

    if [[ -f "${spike}" ]]; then
        awk -F'\t' -v s="${sample}" 'NR>1 {print s"\t"$0}' "${spike}" >> "${SPIKEIN_TSV}"
    fi

    puc="$(spike_pct "${spike}" "pUC19")"; puc="${puc:-NA}"
    lam="$(spike_pct "${spike}" "LAMBDA")"; lam="${lam:-NA}"
    cov="$(parse_cpg_coverage "${cpg}")"
    genome_sites=$(printf '%s\n' "$cov" | cut -f1)
    genome_depth=$(printf '%s\n' "$cov" | cut -f2)
    puc_sites=$(printf '%s\n' "$cov" | cut -f3)
    puc_depth=$(printf '%s\n' "$cov" | cut -f4)
    puc_ratio=$(printf '%s\n' "$cov" | cut -f5)
    lam_sites=$(printf '%s\n' "$cov" | cut -f6)
    lam_depth=$(printf '%s\n' "$cov" | cut -f7)
    lam_ratio=$(printf '%s\n' "$cov" | cut -f8)
    spike_frac=$(printf '%s\n' "$cov" | cut -f9)
    printf '%s\t%s\n' "${sample}" "${cov}" >> "${SPIKECOV_TSV}"

    trim_file="$(find_trim_report "${sample}" "${fq1}")"
    if trim="$(parse_trim_file "${trim_file}")"; then
        trim_ok=$((trim_ok + 1))
    else
        trim_na=$((trim_na + 1))
        trim=$(printf 'NA\tNA\tNA\tNA\tNA')
    fi
    printf '%s\t%s\n' "${sample}" "${trim}" >> "${TRIM_TSV}"
    pct_trim=$(printf '%s\n' "$trim" | cut -f5)

    aln="$(parse_align "${stats}" "${flag}")"
    printf '%s\t%s\n' "${sample}" "${aln}" >> "${ALIGN_TSV}"
    raw_seq=$(printf '%s\n' "$aln" | cut -f1)
    mapped_pct=$(printf '%s\n' "$aln" | cut -f3)
    dup_pct=$(printf '%s\n' "$aln" | cut -f5)
    insert_avg=$(printf '%s\n' "$aln" | cut -f8)

    notes=""
    if [[ "${status}" != "OK" ]]; then
        notes="status=${status}"
        [[ -n "${stage}" ]] && notes="${notes};${stage}"
    fi
    n1=$(gate_low "${lam}" "${LAMBDA_WARN}" "${LAMBDA_FAIL}" "LAMBDA")
    n2=$(gate_high "${puc}" "${PUC19_WARN}" "${PUC19_FAIL}" "pUC19")
    n3=$(gate_high "${mapped_pct}" "${MAP_WARN}" "${MAP_FAIL}" "map_pct")
    n4=$(gate_low "${dup_pct}" "${DUP_WARN}" "${DUP_FAIL}" "dup_pct")
    n5=$(gate_low "${puc_ratio}" "${SPIKE_COV_RATIO_WARN}" "999999" "pUC19_depth_ratio")
    n6=$(gate_low "${lam_ratio}" "${SPIKE_COV_RATIO_WARN}" "999999" "LAMBDA_depth_ratio")
    for n in "$n1" "$n2" "$n3" "$n4" "$n5" "$n6"; do
        [[ -n "$n" ]] && notes="${notes:+$notes;}$n"
    done
    [[ -z "${notes}" ]] && notes="none"
    flag_qc=$(worst_flag "${notes}")
    [[ "${status}" != "OK" ]] && flag_qc="FAIL"

    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
        "${sample}" "${status}" "${flag_qc}" "${notes}" \
        "${raw_seq}" "${mapped_pct}" "${dup_pct}" "${insert_avg}" \
        "${pct_trim}" "${puc}" "${lam}" \
        "${genome_depth}" "${puc_depth}" "${puc_ratio}" \
        "${lam_depth}" "${lam_ratio}" "${spike_frac}" "${genome_sites}" \
        >> "${MASTER_TSV}"

done < "${tmp}/samples.txt"

# If no failures, keep header-only file
if [[ ! -s "${FAIL_TSV}" ]] || [[ $(wc -l < "${FAIL_TSV}") -le 1 ]]; then
    printf 'sample\tfailed_process\texit_code\tnextflow_workdir\n' > "${FAIL_TSV}"
fi

cat > "${README}" <<EOF
Cohort QC tables for sharing (results/final)
===========================================
Generated: $(date -Is)

Pipeline outputs stay under results/<step>/.
This folder is only rolled-up tables to hand to other people.

Share
-----
cohort_qc_report.tsv   main table (PASS/WARN/FAIL)
samples_status.tsv     finished vs not
spikein_summary.tsv    pUC19 / Lambda %% methylation (conversion)
spikein_coverage.tsv   spike-in vs genome mean CpG depth
align_stats.tsv        mapping %% / dup %% / insert size
trim_metrics.tsv       trim survival (if trim reports present)
qc_thresholds.tsv      cutoffs used
README.txt             this file

Plus MultiQC HTML under results/ (not copied here).

Internal
--------
pipeline_failures.tsv  Nextflow debug only

Spike-ins (EM-seq)
------------------
Conversion: LAMBDA < ${LAMBDA_FAIL}% methylated; pUC19 > ${PUC19_FAIL}% methylated
Amount: compare pUC19_mean_depth / LAMBDA_mean_depth to genome_mean_depth
  (ratios >> 1 means relatively more spike-in coverage; you do not need much).
  spikein_call_fraction = spike-in CpG calls / all CpG calls.

Thresholds this run:
  LAMBDA_WARN=${LAMBDA_WARN} LAMBDA_FAIL=${LAMBDA_FAIL}
  PUC19_WARN=${PUC19_WARN} PUC19_FAIL=${PUC19_FAIL}
  MAP_WARN=${MAP_WARN} MAP_FAIL=${MAP_FAIL}
  DUP_WARN=${DUP_WARN} DUP_FAIL=${DUP_FAIL}
  SPIKE_COV_RATIO_WARN=${SPIKE_COV_RATIO_WARN}
EOF

echo "Wrote ${FINAL}/"
ls -1 "${FINAL}"
echo "Trim metrics: ${trim_ok} parsed, ${trim_na} NA"
if [[ "${trim_ok}" -eq 0 ]]; then
    echo "ERROR: trim_metrics.tsv is all NA — missing ${TRIMMED}/*trimming_report.txt" >&2
    exit 1
fi
