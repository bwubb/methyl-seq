#!/usr/bin/env python3
"""
Build a multi-sample VCF from gene-panel biscuit SNP TSV.

TSV columns:
  sample gene chrom start end ref alt gt alleles cov frac

  python scripts/gene_snps_to_vcf.py \\
    --input results/variants/gene_panel/all_brca_tp53_snps.tsv \\
    --out results/variants/gene_panel/brca_tp53_cov10.vcf \\
    --min-cov 10
"""
from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from datetime import datetime
from pathlib import Path


def main():
    ap=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input",type=Path,required=True,help="all_brca_tp53_snps.tsv")
    ap.add_argument("--out",type=Path,required=True,help="output .vcf")
    ap.add_argument("--min-cov",type=int,default=0)
    ap.add_argument("--keep-ref",action="store_true",help="keep GT 0/0 (default: drop)")
    args=ap.parse_args()

    if not args.input.is_file():
        sys.exit(f"Missing {args.input}")

    # (chrom,pos,ref,alt) -> sample -> (gt,cov,frac)
    sites=defaultdict(dict)
    genes=defaultdict(set)
    samples=set()

    with args.input.open() as fh:
        header=fh.readline().rstrip("\n").split("\t")
        col={name:i for i,name in enumerate(header)}
        for need in ("sample","gene","chrom","start","ref","alt","gt","cov"):
            if need not in col:
                sys.exit(f"Missing column '{need}' in {args.input}")

        for line in fh:
            p=line.rstrip("\n").split("\t")
            sample=p[col["sample"]]
            gene=p[col["gene"]]
            chrom=p[col["chrom"]]
            start=int(p[col["start"]])
            ref=p[col["ref"]].upper()
            alt=p[col["alt"]].upper()
            gt=p[col["gt"]].replace("|","/")
            cov=int(float(p[col["cov"]]))
            frac=p[col["frac"]] if "frac" in col else "."

            if alt in {"N",".","*"}:
                continue
            if not args.keep_ref and gt in {"0/0"}:
                continue
            if cov<args.min_cov:
                continue
            if len(ref)!=1 or len(alt)!=1:
                continue

            pos=start+1
            key=(chrom,pos,ref,alt)
            samples.add(sample)
            genes[key].add(gene)
            sites[key][sample]=(gt,cov,frac)

    if not sites:
        sys.exit("No sites left after filters")

    sample_list=sorted(samples,key=lambda s:(len(s),s))
    keys=sorted(sites.keys(),key=lambda k:(k[0],k[1],k[2],k[3]))

    args.out.parent.mkdir(parents=True,exist_ok=True)
    with args.out.open("w") as out:
        out.write("##fileformat=VCFv4.2\n")
        out.write(f"##fileDate={datetime.now():%Y%m%d}\n")
        out.write("##source=gene_snps_to_vcf.py\n")
        out.write('##INFO=<ID=GENE,Number=.,Type=String,Description="Gene window(s)">\n')
        out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        out.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="biscuit snp bed depth">\n')
        out.write('##FORMAT=<ID=AF,Number=1,Type=Float,Description="biscuit snp bed alt fraction">\n')
        for chrom in sorted({k[0] for k in keys}):
            out.write(f"##contig=<ID={chrom}>\n")
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT")
        for s in sample_list:
            out.write(f"\t{s}")
        out.write("\n")

        for key in keys:
            chrom,pos,ref,alt=key
            info="GENE="+",".join(sorted(genes[key]))
            out.write(f"{chrom}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t{info}\tGT:DP:AF")
            by=sites[key]
            for s in sample_list:
                if s not in by:
                    out.write("\t./.:.:.")
                    continue
                gt,cov,frac=by[s]
                try:
                    af=f"{float(frac):.4g}"
                except ValueError:
                    af="."
                out.write(f"\t{gt}:{cov}:{af}")
            out.write("\n")

    print(f"Wrote {args.out}: {len(keys)} sites, {len(sample_list)} samples",flush=True)


if __name__=="__main__":
    main()
