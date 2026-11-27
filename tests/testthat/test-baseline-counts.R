library(testthat)
library(JumbleCNV)

# Counts of the fixture BAM against the baseline in tests/testthat/baseline/ (inst/scripts/make_test_baselines.R),
# unchanged since 0.6.

read_baseline <- function(name) {
  x <- data.table::fread(testthat::test_path("baseline", name), na.strings = "NA")
  x[, chromosome := as.character(chromosome)]
  x
}

test_that("counting the fixture BAM reproduces the baseline counts exactly (panel and whole-genome bins)", {
  bam <- system.file("extdata", "test_sample.bam", package = "JumbleCNV")
  if (bam == "") bam <- "inst/extdata/test_sample.bam"
  skip_if(!file.exists(bam), "Fixture BAM not found")
  bed <- system.file("testdata", "gene_panel", "synthetic_panel.bed", package = "JumbleCNV")
  if (bed == "") bed <- "inst/testdata/gene_panel/synthetic_panel.bed"
  as_table <- function(counts) data.table::data.table(
    chromosome = as.character(GenomicRanges::seqnames(counts$ranges)), start = GenomicRanges::start(counts$ranges),
    end = GenomicRanges::end(counts$ranges), count = counts$count, count_short = counts$count_short,
    count_medium = counts$count_medium)
  expect_equal(as_table(generate_counts(bam, target_bed = bed)), read_baseline("counts_panel.tsv"), ignore_attr = TRUE)
  wgs <- as_table(generate_counts(bam, target_bed = NULL, wgs_bin_size = 10000))
  expect_equal(wgs, read_baseline("counts_wgs_10000.tsv"), ignore_attr = TRUE)
})
