library(testthat)
library(JumbleCNV)

# The bin definition is frozen (inst/schema/counts_schema.md): the bins derived from a BED and chromosome lengths, and
# the whole-genome bins from chromosome lengths and a bin size, must stay identical, or every existing counts file is
# orphaned. A deliberate change needs a schema version bump and a mapping for existing files;
# then regenerate the golden files.

golden_dir <- function() {
  d <- testthat::test_path("golden")
  if (!dir.exists(d)) d <- "tests/testthat/golden"
  d
}
fixture_bed <- function() {
  f <- system.file("testdata", "gene_panel", "synthetic_panel.bed", package = "JumbleCNV")
  if (f == "") f <- "inst/testdata/gene_panel/synthetic_panel.bed"
  f
}
chromlength_1_2 <- c("1" = 249250621, "2" = 243199373)

test_that("panel bin definition from a BED is unchanged", {
  raw <- JumbleCNV:::load_target_bed(fixture_bed())
  bins <- sort(c(JumbleCNV:::create_target_bins(raw), JumbleCNV:::create_background_bins(raw, chromlength_1_2)))
  golden <- data.table::fread(file.path(golden_dir(), "bin_definition_synthetic_panel.tsv"))
  expect_equal(length(bins), nrow(golden))
  expect_identical(as.character(GenomicRanges::seqnames(bins)), as.character(golden$chromosome))
  expect_identical(GenomicRanges::start(bins), as.integer(golden$start))
  expect_identical(GenomicRanges::end(bins), as.integer(golden$end))
  digests <- data.table::fread(file.path(golden_dir(), "bin_definition_digests.tsv"), header = FALSE)
  expect_identical(bin_definition_digest(bins), digests[V1 == "panel_synthetic"]$V3)
})

test_that("whole-genome bin definition is unchanged", {
  wgs <- JumbleCNV:::create_wgs_bins(chromlength_1_2, 10000)
  digests <- data.table::fread(file.path(golden_dir(), "bin_definition_digests.tsv"), header = FALSE)
  expect_equal(length(wgs), digests[V1 == "wgs_10000_chr1_2"]$V2)
  expect_identical(bin_definition_digest(wgs), digests[V1 == "wgs_10000_chr1_2"]$V3)
})

test_that("the fixture counts and reference share the frozen bin definition", {
  td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
  if (td == "") td <- "inst/testdata/gene_panel"
  digests <- data.table::fread(file.path(golden_dir(), "bin_definition_digests.tsv"), header = FALSE)
  counts <- readRDS(file.path(td, "samples", "test_sample_1.counts.RDS"))
  reference <- readRDS(file.path(td, "reference.RDS"))
  expect_identical(bin_definition_digest(counts$ranges), digests[V1 == "panel_synthetic"]$V3)
  expect_identical(bin_definition_digest(reference$ranges), digests[V1 == "panel_synthetic"]$V3)
})

test_that("whole-genome bins end one to two bin lengths before the chromosome end; impossible sizes stop", {
  for (len in c(1000, 1050, 1199)) {
    b <- JumbleCNV:::create_wgs_bins(c("1" = len), 100)
    last_end <- max(GenomicRanges::end(b))
    expect_true(last_end <= len - 100 && last_end > len - 200, info = len)
    expect_identical(min(GenomicRanges::start(b)), 1L)
  }
  expect_error(JumbleCNV:::create_wgs_bins(c("1" = 1000, "2" = 150), 100), "Chromosome\\(s\\) 2 are shorter than two bins")
  expect_error(JumbleCNV:::create_wgs_bins(c("1" = 1000), 0), "positive whole number")
  expect_error(JumbleCNV:::create_wgs_bins(c("1" = 1000), 10.5), "positive whole number")
})

test_that("a target bin past a chromosome end stops the counting", {
  bam <- write_probe_bam(random_probe_records(20, 31))
  bed <- tempfile(fileext = ".bed")
  writeLines(c("1\t10\t60\tEDGE", "1\t5000\t5200\tINNER"), bed)
  expect_error(suppressMessages(generate_counts(bam, target_bed = bed)), "extend past a chromosome end \\(first on chromosome 1\\)")
  writeLines(c("1\t249250580\t249250600\tEND", "1\t5000\t5200\tINNER"), bed)
  expect_error(suppressMessages(generate_counts(bam, target_bed = bed)), "extend past a chromosome end \\(first on chromosome 1\\)")
  writeLines("1\t5000\t5200\tINNER", bed)
  expect_gt(length(suppressMessages(generate_counts(bam, target_bed = bed))$ranges), 0)
  expect_equal(JumbleCNV:::get_bam_info(bam)$header_length, probe_chrom_lengths)
  # sequences outside 1-22, X and Y are checked against their own length
  mt <- GenomicRanges::GRanges("MT", IRanges::IRanges(c(16300, 16500), width = 200))
  expect_error(JumbleCNV:::check_bins_within_chromosomes(mt, c(MT = 16569)), "1 target bin\\(s\\) extend past a chromosome end \\(first on chromosome MT\\)")
  expect_null(JumbleCNV:::check_bins_within_chromosomes(mt[1], c(MT = 16569)))
})

test_that("the bin-definition digest is the md5 of one line-feed-ended line per bin", {
  bins <- GenomicRanges::GRanges("1", IRanges::IRanges(c(1, 201, 401), c(200, 400, 600)))
  f <- tempfile()
  writeBin(charToRaw("1\t1\t200\n1\t201\t400\n1\t401\t600\n"), f)
  expect_identical(bin_definition_digest(bins), unname(tools::md5sum(f)))
})
