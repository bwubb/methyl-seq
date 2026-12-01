#!/usr/bin/env Rscript
# One chromosome, one contrast — meant to be bsub'd many times on LPC.
#
# Example:
#   Rscript scripts/dmr/run_dmr_chrom.R \
#     --chrom 1 \
#     --contrast case_control \
#     --group1 Case --group2 Control \
#     --methyl-dir results/methylation/methyldackel_snpmasked \
#     --phenotype metadata/phenotype.tsv \
#     --outdir results/dmr/case_vs_control
#
# BedGraph name patterns accepted (snpmasked only — no unmasked fallback):
#   {sample}_CpG.snpmasked.bedGraph
#   {sample}_CpG.snpmasked.bedGraph.gz

suppressPackageStartupMessages({
  for (pkg in c("optparse", "data.table", "DSS", "bsseq")) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Missing R package: ", pkg)
    }
  }
  library(optparse)
  library(data.table)
  library(DSS)
  library(bsseq)
})

option_list <- list(
  make_option("--chrom", type = "character"),
  make_option("--contrast", type = "character", default = "case_control",
              help = "phenotype column name"),
  make_option("--group1", type = "character"),
  make_option("--group2", type = "character"),
  make_option("--methyl-dir", type = "character",
              default = "results/methylation/methyldackel_snpmasked"),
  make_option("--phenotype", type = "character",
              default = "metadata/phenotype.tsv"),
  make_option("--outdir", type = "character", default = "results/dmr"),
  make_option("--min-depth", type = "integer", default = 5),
  make_option("--min-samples", type = "integer", default = 8),
  make_option("--fdr", type = "double", default = 0.05),
  make_option("--delta", type = "double", default = 0.1)
)
opt <- parse_args(OptionParser(option_list = option_list))
stopifnot(!is.null(opt$chrom), !is.null(opt$group1), !is.null(opt$group2))

dir.create(opt$outdir, recursive = TRUE, showWarnings = FALSE)
chrom <- opt$chrom
chrom_alts <- unique(c(chrom, paste0("chr", chrom), sub("^chr", "", chrom)))

pheno <- fread(opt$phenotype, sep = "\t")
stopifnot("sample" %in% names(pheno), opt$contrast %in% names(pheno))
pheno[, sample := as.character(sample)]
pheno <- pheno[!is.na(get(opt$contrast)) & get(opt$contrast) != ""]
pheno <- pheno[get(opt$contrast) %in% c(opt$group1, opt$group2)]

find_bg <- function(sample, methyl_dir) {
  cands <- c(
    file.path(methyl_dir, sprintf("%s_CpG.snpmasked.bedGraph", sample)),
    file.path(methyl_dir, sprintf("%s_CpG.snpmasked.bedGraph.gz", sample))
  )
  hit <- cands[file.exists(cands)]
  if (!length(hit)) return(NA_character_)
  hit[[1]]
}

pheno[, bedgraph := vapply(sample, find_bg, character(1), methyl_dir = opt$`methyl-dir`)]
missing <- pheno[is.na(bedgraph), sample]
if (length(missing)) {
  message("Dropping samples with no bedGraph: ", paste(missing, collapse = ", "))
  pheno <- pheno[!is.na(bedgraph)]
}
if (nrow(pheno) < 4) stop("Too few samples with bedGraphs for contrast")

g1 <- pheno[get(opt$contrast) == opt$group1, sample]
g2 <- pheno[get(opt$contrast) == opt$group2, sample]
message("chrom=", chrom,
        " contrast=", opt$contrast,
        " ", opt$group1, "=", length(g1),
        " vs ", opt$group2, "=", length(g2))

read_chrom <- function(path, sample, chrom_alts, min_depth) {
  dt <- fread(path, sep = "\t", header = FALSE, showProgress = FALSE)
  if (nrow(dt) && (dt[[1]][1] %in% c("track", "browser") || startsWith(as.character(dt[[1]][1]), "#"))) {
    dt <- dt[-1]
  }
  if (ncol(dt) < 6) stop("Bad bedGraph: ", path)
  setnames(dt, 1:6, c("chr", "start", "end", "pct", "meth", "unmeth"))
  dt <- dt[chr %in% chrom_alts]
  dt[, cov := as.integer(meth) + as.integer(unmeth)]
  dt <- dt[cov >= min_depth]
  dt[, `:=`(
    sample = sample,
    pos = as.integer(start) + 1L,
    meth = as.integer(meth),
    cov = as.integer(cov)
  )]
  dt[, .(chr, pos, meth, cov, sample)]
}

chunks <- lapply(seq_len(nrow(pheno)), function(i) {
  message("  read ", pheno$sample[i])
  read_chrom(pheno$bedgraph[i], pheno$sample[i], chrom_alts, opt$`min-depth`)
})
all_cpg <- rbindlist(chunks)
if (!nrow(all_cpg)) {
  message("No sites on chrom ", chrom, " — writing empty stubs")
  fwrite(data.table(), file.path(opt$outdir, sprintf("dml_%s.tsv.gz", chrom)))
  fwrite(data.table(), file.path(opt$outdir, sprintf("dmr_%s.tsv", chrom)))
  quit(save = "no", status = 0)
}

# unify chr naming to the first alt that appears
all_cpg[, chr := as.character(chr)]
site_n <- all_cpg[, .N, by = .(chr, pos)]
keep <- site_n[N >= opt$`min-samples`, .(chr, pos)]
all_cpg <- merge(all_cpg, keep, by = c("chr", "pos"))
message("sites kept: ", nrow(keep))

samp <- pheno$sample
Mwide <- dcast(all_cpg, chr + pos ~ sample, value.var = "meth", fill = 0L)
Cwide <- dcast(all_cpg, chr + pos ~ sample, value.var = "cov", fill = 0L)
M <- as.matrix(Mwide[, ..samp])
C <- as.matrix(Cwide[, ..samp])

bs <- BSseq(M = M, Cov = C, sampleNames = samp,
            chr = Mwide$chr, pos = Mwide$pos)
pData(bs)$group <- pheno[[opt$contrast]]

dml <- DMLtest(bs, group1 = g1, group2 = g2, smoothing = TRUE)
dml_dt <- as.data.table(dml)
fwrite(dml_dt, file.path(opt$outdir, sprintf("dml_%s.tsv.gz", chrom)), sep = "\t")

dml_sig <- tryCatch(
  callDML(dml, delta = opt$delta, p.threshold = opt$fdr),
  error = function(e) data.frame()
)
dmr <- tryCatch(
  callDMR(dml, delta = opt$delta, p.threshold = opt$fdr),
  error = function(e) data.frame()
)
fwrite(as.data.table(dml_sig), file.path(opt$outdir, sprintf("dml_sig_%s.tsv", chrom)), sep = "\t")
fwrite(as.data.table(dmr), file.path(opt$outdir, sprintf("dmr_%s.tsv", chrom)), sep = "\t")

message("Done chrom ", chrom,
        " DMLs_sig=", nrow(dml_sig),
        " DMRs=", nrow(dmr))
