#!/usr/bin/env python3
"""
Intersect biscuit *_snp.bed.gz with BRCA1/BRCA2/TP53 windows.

  python scripts/extract_gene_snps.py \\
    --snp-dir results/variants/biscuit \\
    --outdir results/variants/gene_panel \\
    --min-cov 10
"""
from __future__ import annotations

import argparse
import gzip
import sys
from pathlib import Path

# GRCh38, no chr prefix (matches biscuit beds / MethylDackel)
DEFAULT_GENES=[
    ("17",43044295,43125483,"BRCA1"),
    ("13",32315474,32400266,"BRCA2"),
    ("17",7661779,7687550,"TP53"),
]


def open_text(path:Path):
    if str(path).endswith(".gz"):
        return gzip.open(path,"rt")
    return path.open()


def load_genes(bed:Path|None):
    if bed is None:
        return list(DEFAULT_GENES)
    rows=[]
    with open_text(bed) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#") or line.startswith("track"):
                continue
            p=line.rstrip("\n").split("\t")
            if len(p)<4:
                continue
            rows.append((p[0],int(p[1]),int(p[2]),p[3]))
    if not rows:
        sys.exit(f"No gene intervals in {bed}")
    return rows


def hit_gene(chrom:str,start:int,end:int,genes):
    for gchrom,gstart,gend,gname in genes:
        if chrom==gchrom and start<gend and end>gstart:
            return gname
    return None


def main():
    ap=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--snp-dir",type=Path,default=Path("results/variants/biscuit"))
    ap.add_argument("--outdir",type=Path,default=Path("results/variants/gene_panel"))
    ap.add_argument("--genes",type=Path,default=None,help="optional 4-col bed; default BRCA1/2/TP53 GRCh38")
    ap.add_argument("--min-cov",type=int,default=0)
    ap.add_argument("--keep-ref",action="store_true",help="keep GT 0/0 (default: drop)")
    args=ap.parse_args()

    genes=load_genes(args.genes)
    snps=sorted(args.snp_dir.glob("*_snp.bed.gz"))
    if not snps:
        snps=sorted(args.snp_dir.glob("*_snp.bed"))
    if not snps:
        sys.exit(f"No *_snp.bed.gz under {args.snp_dir}")

    args.outdir.mkdir(parents=True,exist_ok=True)
    genes_bed=args.outdir/"brca_tp53.bed"
    with genes_bed.open("w") as fh:
        for chrom,start,end,name in genes:
            fh.write(f"{chrom}\t{start}\t{end}\t{name}\n")

    all_tsv=args.outdir/"all_brca_tp53_snps.tsv"
    counts_tsv=args.outdir/"snp_gene_counts.tsv"

    with all_tsv.open("w") as all_fh,counts_tsv.open("w") as cnt_fh:
        all_fh.write("sample\tgene\tchrom\tstart\tend\tref\talt\tgt\talleles\tcov\tfrac\n")
        cnt_fh.write("sample\tBRCA1\tBRCA2\tTP53\ttotal\n")

        for snp in snps:
            sample=snp.name.replace("_snp.bed.gz","").replace("_snp.bed","")
            counts={"BRCA1":0,"BRCA2":0,"TP53":0}
            n_raw=n_keep=0

            with open_text(snp) as fh:
                for line in fh:
                    if not line.strip() or line.startswith("#") or line.startswith("track"):
                        continue
                    p=line.rstrip("\n").split("\t")
                    if len(p)<9:
                        continue
                    chrom,start_s,end_s,ref,alt,gt=p[0],p[1],p[2],p[3],p[4],p[5]
                    alleles,cov_s,frac=p[6],p[7],p[8]
                    try:
                        start,end,cov=int(start_s),int(end_s),int(float(cov_s))
                    except ValueError:
                        continue
                    gene=hit_gene(chrom,start,end,genes)
                    if gene is None:
                        continue
                    n_raw+=1
                    if alt.upper() in {"N",".","*"}:
                        continue
                    if not args.keep_ref and gt in {"0/0","0|0"}:
                        continue
                    if cov<args.min_cov:
                        continue
                    n_keep+=1
                    if gene in counts:
                        counts[gene]+=1
                    all_fh.write(
                        f"{sample}\t{gene}\t{chrom}\t{start}\t{end}\t{ref}\t{alt}\t{gt}\t{alleles}\t{cov}\t{frac}\n"
                    )

            total=counts["BRCA1"]+counts["BRCA2"]+counts["TP53"]
            cnt_fh.write(
                f"{sample}\t{counts['BRCA1']}\t{counts['BRCA2']}\t{counts['TP53']}\t{total}\n"
            )
            print(f"{sample}: raw={n_raw} keep={n_keep}",flush=True)

    print(f"Wrote {all_tsv}",flush=True)
    print(f"Wrote {counts_tsv}",flush=True)


if __name__=="__main__":
    main()
