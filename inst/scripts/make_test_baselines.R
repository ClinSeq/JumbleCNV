# The regression baselines in tests/testthat/baseline/, made from the synthetic fixtures (inst/testdata/gene_panel/,
# inst/extdata/test_sample.bam): counts of the fixture BAM on the panel bins and on 10 kb whole-genome bins
# (test-baseline-counts.R), and the outputs of run_jumble() on both test samples with both correction methods
# (test-baseline-0.7.R). Run from the package root:
#   Rscript inst/scripts/make_test_baselines.R
# Deterministic: the seed is set below before every run.

suppressPackageStartupMessages({
  library(data.table)
  devtools::load_all(".", quiet = TRUE)
})

SEED <- 20261007
out_dir <- "tests/testthat/baseline"
td <- "inst/testdata/gene_panel"
bam <- "inst/extdata/test_sample.bam"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

write_tsv <- function(x, name) fwrite(x, file.path(out_dir, name), sep = "\t", na = "NA", quote = FALSE)

# 1. Counts of the fixture BAM: panel bins and 10 kb whole-genome bins.
counts_table <- function(counts) {
  data.table(chromosome = as.character(GenomicRanges::seqnames(counts$ranges)),
             start = GenomicRanges::start(counts$ranges), end = GenomicRanges::end(counts$ranges),
             count = counts$count, count_short = counts$count_short, count_medium = counts$count_medium)
}
write_tsv(counts_table(generate_counts(bam, target_bed = file.path(td, "synthetic_panel.bed"))), "counts_panel.tsv")
write_tsv(counts_table(generate_counts(bam, target_bed = NULL, wgs_bin_size = 10000)), "counts_wgs_10000.tsv")

# 2. run_jumble() on both test samples with both correction methods.
runs <- CJ(sample = c("test_sample_1", "test_sample_2"), correction = c("optim", "rlm"))
for (i in seq_len(nrow(runs))) {
  s <- runs$sample[i]; corr <- runs$correction[i]
  vcf <- file.path(td, "samples", paste0(s, ".vcf.gz"))
  if (!file.exists(vcf)) vcf <- NULL
  tmp <- tempfile(); dir.create(tmp)
  set.seed(SEED)
  res <- suppressMessages(run_jumble(file.path(td, "samples", paste0(s, ".counts.RDS")), file.path(td, "reference.RDS"),
                                     output_dir = tmp, snp_vcf = vcf, correction = corr))
  prefix <- paste0(s, ".", corr, ".")
  targets <- fread(file.path(tmp, paste0(s, ".jumble.csv")))
  keep <- intersect(c("bin", "chromosome", "start", "end", "is_target", "count", "count_short", "gc", "rawLR",
                      "log2", "log2_short", "segment", "smooth_log2", "maf", "long_median", "local_snp_bg"),
                    names(targets))
  write_tsv(targets[, ..keep], paste0(prefix, "targets.tsv"))
  write_tsv(fread(file.path(tmp, paste0(s, ".cns"))), paste0(prefix, "segments.tsv"))
  write_tsv(fread(file.path(tmp, paste0(s, ".qc.csv"))), paste0(prefix, "qc.tsv"))
  features <- file.path(tmp, paste0(s, ".cn_features.csv"))
  if (file.exists(features)) write_tsv(fread(features), paste0(prefix, "cn_features.tsv"))
  snps <- file.path(tmp, paste0(s, ".jumble_snps.csv"))
  if (file.exists(snps) && corr == "optim") write_tsv(fread(snps), paste0(s, ".snps.tsv"))
  unlink(tmp, recursive = TRUE)
}

# 3. Manifest.
pkgs <- c("JumbleCNV", "data.table", "GenomicRanges", "Rsamtools")
manifest <- data.table(item = c("seed", "R", pkgs),
                       value = c(SEED, R.version.string,
                                 vapply(pkgs, function(p) as.character(utils::packageVersion(p)), character(1))))
write_tsv(manifest, "manifest.tsv")
cat("Baseline written to", out_dir, "\n")
