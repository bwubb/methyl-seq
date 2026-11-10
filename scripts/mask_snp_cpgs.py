#!/usr/bin/env python3
"""
Drop MethylDackel CpGs overlapping C/T or G/A biscuit SNPs.

Single-sample (Nextflow / parallel):
  python scripts/mask_snp_cpgs.py \\
    --bedgraph 1121_CpG.bedGraph \\
    --snp 1121_snp.bed.gz \\
    --out 1121_CpG.snpmasked.bedGraph \\
    --summary 1121_snp_mask.tsv

Batch (serial, optional):
  python scripts/mask_snp_cpgs.py --batch \\
    --methyl-dir results/methylation/methyldackel \\
    --snp-dir results/variants/biscuit \\
    --outdir results/methylation/methyldackel_snpmasked
"""
from __future__ import annotations

import argparse
import gzip
import sys
from pathlib import Path

DANGEROUS = {("C", "T"), ("T", "C"), ("G", "A"), ("A", "G")}


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return path.open()


def load_dangerous_snp_intervals(snp_bed: Path) -> dict[str, list[tuple[int, int]]]:
    by_chrom: dict[str, list[tuple[int, int]]] = {}
    with open_text(snp_bed) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#") or line.startswith("track"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 5:
                continue
            chrom, start_s, end_s, ref, alt = p[0], p[1], p[2], p[3], p[4]
            if (ref, alt) not in DANGEROUS:
                continue
            try:
                start, end = int(start_s), int(end_s)
            except ValueError:
                continue
            by_chrom.setdefault(chrom, []).append((start, end))
    for chrom in by_chrom:
        by_chrom[chrom].sort()
    return by_chrom


def overlaps(start: int, end: int, intervals: list[tuple[int, int]]) -> bool:
    if not intervals:
        return False
    lo, hi = 0, len(intervals)
    while lo < hi:
        mid = (lo + hi) // 2
        if intervals[mid][1] <= start:
            lo = mid + 1
        else:
            hi = mid
    i = lo
    while i < len(intervals) and intervals[i][0] < end:
        if intervals[i][1] > start:
            return True
        i += 1
    return False


def mask_one(bedgraph: Path, snp_bed: Path, out_bg: Path) -> tuple[int, int]:
    snps = load_dangerous_snp_intervals(snp_bed)
    n_in = n_out = 0
    out_bg.parent.mkdir(parents=True, exist_ok=True)
    with open_text(bedgraph) as inp, out_bg.open("w") as out:
        for line in inp:
            if line.startswith("#") or line.startswith("track") or line.startswith("browser"):
                out.write(line)
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 4:
                continue
            try:
                start, end = int(p[1]), int(p[2])
            except ValueError:
                continue
            n_in += 1
            if overlaps(start, end, snps.get(p[0], [])):
                continue
            out.write(line if line.endswith("\n") else line + "\n")
            n_out += 1
    return n_in, n_out


def run_one(bedgraph: Path, snp: Path, out: Path, summary: Path, sample: str):
    n_in, n_out = mask_one(bedgraph, snp, out)
    n_drop = n_in - n_out
    pct = (100.0 * n_drop / n_in) if n_in else 0.0
    summary.parent.mkdir(parents=True, exist_ok=True)
    with summary.open("w") as fh:
        fh.write("sample\tn_in\tn_out\tn_dropped\tpct_dropped\n")
        fh.write(f"{sample}\t{n_in}\t{n_out}\t{n_drop}\t{pct:.4f}\n")
    print(f"{sample}: in={n_in} out={n_out} dropped={n_drop} ({pct:.3f}%)", flush=True)


def run_batch(methyl_dir: Path, snp_dir: Path, outdir: Path, summary_path: Path):
    bgs = sorted(methyl_dir.glob("*_CpG.bedGraph")) + sorted(methyl_dir.glob("*_CpG.bedGraph.gz"))
    if not bgs:
        sys.exit(f"No *_CpG.bedGraph under {methyl_dir}")
    rows = []
    for bg in bgs:
        sample = bg.name.replace("_CpG.bedGraph.gz", "").replace("_CpG.bedGraph", "")
        snp = snp_dir / f"{sample}_snp.bed.gz"
        if not snp.is_file():
            print(f"SKIP {sample}: missing {snp.name}", flush=True)
            continue
        out_bg = outdir / f"{sample}_CpG.snpmasked.bedGraph"
        n_in, n_out = mask_one(bg, snp, out_bg)
        n_drop = n_in - n_out
        pct = (100.0 * n_drop / n_in) if n_in else 0.0
        print(f"{sample}: in={n_in} out={n_out} dropped={n_drop} ({pct:.3f}%)", flush=True)
        rows.append((sample, n_in, n_out, n_drop, pct))
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    with summary_path.open("w") as fh:
        fh.write("sample\tn_in\tn_out\tn_dropped\tpct_dropped\n")
        for sample, n_in, n_out, n_drop, pct in rows:
            fh.write(f"{sample}\t{n_in}\t{n_out}\t{n_drop}\t{pct:.4f}\n")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bedgraph", type=Path, help="one MethylDackel CpG bedGraph")
    ap.add_argument("--snp", type=Path, help="one biscuit *_snp.bed.gz")
    ap.add_argument("--out", type=Path, help="filtered bedGraph out")
    ap.add_argument("--summary", type=Path, help="one-line (or header+line) summary tsv")
    ap.add_argument("--sample", default=None, help="sample id (default: infer from bedgraph name)")
    ap.add_argument("--batch", action="store_true")
    ap.add_argument("--methyl-dir", type=Path, default=Path("results/methylation/methyldackel"))
    ap.add_argument("--snp-dir", type=Path, default=Path("results/variants/biscuit"))
    ap.add_argument("--outdir", type=Path, default=Path("results/methylation/methyldackel_snpmasked"))
    ap.add_argument("--batch-summary", type=Path, default=Path("results/delivery/snp_mask_summary.tsv"))
    args = ap.parse_args()

    if args.batch:
        run_batch(args.methyl_dir, args.snp_dir, args.outdir, args.batch_summary)
        return

    if not (args.bedgraph and args.snp and args.out and args.summary):
        sys.exit("Single-sample mode needs --bedgraph --snp --out --summary (or use --batch)")

    sample = args.sample
    if not sample:
        sample = args.bedgraph.name.replace("_CpG.bedGraph.gz", "").replace("_CpG.bedGraph", "")
        sample = sample.replace("_CpG.snpmasked", "")
    run_one(args.bedgraph, args.snp, args.out, args.summary, sample)


if __name__ == "__main__":
    main()
