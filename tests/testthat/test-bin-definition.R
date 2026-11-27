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
