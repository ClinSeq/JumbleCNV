# run_jumble() given a BAM file counts it as generate_counts() counts the reference's normals.

probe_reference <- function(bins, flag = 2816, count_source = "fragment_midpoint") {
  list(ranges = bins, chromlength = probe_chrom_lengths, flag = flag, count_source = count_source, genome = "hg19")
}

test_that("a BAM is counted on the reference's bins with the package counter, whatever its chromosome naming", {
  records <- random_probe_records(1500, 7)
  bins <- random_probe_bins(107)
  plain <- write_probe_bam(records)
  prefixed <- write_probe_bam(records, chrom_prefix = "chr")
  expected <- count_fragment_midpoints(plain, bins, count_source = "fragment_midpoint")
  for (bam in c(plain, prefixed)) {
    got <- suppressMessages(JumbleCNV:::generate_counts_from_bam(bam, probe_reference(bins), tempdir()))
    expect_identical(got$count, expected$count)
    expect_identical(got$count_short, expected$count_short)
    expect_identical(got$count_medium, expected$count_medium)
    expect_identical(got$ranges, bins)
    expect_identical(got$count_source, "fragment_midpoint")
  }
  expect_gt(sum(expected$count), 0)
})

test_that("the reference's flag mask is used", {
  records <- random_probe_records(1500, 8)
  bins <- random_probe_bins(108)
  bam <- write_probe_bam(records)
  got <- suppressMessages(JumbleCNV:::generate_counts_from_bam(bam, probe_reference(bins, flag = 1024), tempdir()))
  expect_identical(got$count, count_fragment_midpoints(bam, bins, flag_mask = 1024, count_source = "fragment_midpoint")$count)
  expect_identical(got$flag, 1024)
  expect_false(identical(got$count, count_fragment_midpoints(bam, bins, flag_mask = 2816, count_source = "fragment_midpoint")$count))
})

test_that("bins on a chromosome the BAM lacks, or another kind of count, stop with a clear error", {
  bam <- write_probe_bam(random_probe_records(50, 9))
  b <- random_probe_bins(109)
  bins <- GenomicRanges::GRanges(c(as.character(GenomicRanges::seqnames(b)), "3"),
                                 IRanges::IRanges(c(GenomicRanges::start(b), 1001L), c(GenomicRanges::end(b), 2000L)))
  expect_error(suppressMessages(JumbleCNV:::generate_counts_from_bam(bam, probe_reference(bins), tempdir())),
               "chromosomes the BAM file does not have: 3")
  expect_error(suppressMessages(JumbleCNV:::generate_counts_from_bam(bam, probe_reference(random_probe_bins(109),
                                                                       count_source = "other"), tempdir())),
               "kinds are never mixed")
})

test_that("a run from the fixture BAM equals the run from its counts file", {
  td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
  if (td == "") td <- "inst/testdata/gene_panel"
  bam <- system.file("extdata", "test_sample.bam", package = "JumbleCNV")
  if (bam == "") bam <- "inst/extdata/test_sample.bam"
  ref <- file.path(td, "reference.RDS")
  set.seed(1)
  from_bam <- suppressMessages(run_jumble(bam, ref, output_dir = tempfile(), annotation_mode = "none"))
  set.seed(1)
  from_counts <- suppressMessages(run_jumble(file.path(td, "samples", "test_sample_1.counts.RDS"), ref,
                                             output_dir = tempfile(), annotation_mode = "none"))
  expect_identical(from_bam$targets$count, from_counts$targets$count)
  expect_equal(from_bam$targets$log2, from_counts$targets$log2)
  expect_equal(from_bam$segments[, .(chromosome, start, end, mean)], from_counts$segments[, .(chromosome, start, end, mean)])
  if (requireNamespace("bamsignals", quietly = TRUE)) {
    old <- bamsignals::bamCount(bam, readRDS(ref)$ranges, paired.end = "midpoint", mapq = 20, filteredFlag = 2816, verbose = FALSE)
    expect_identical(from_bam$targets$count[order(from_bam$targets$bin)], as.integer(old))
  }
})

test_that("a BAM is counted as the reference's kind of count", {
  records <- random_probe_records(1500, 11)
  bins <- random_probe_bins(111)
  bam <- write_probe_bam(records)
  inward <- suppressMessages(JumbleCNV:::generate_counts_from_bam(
    bam, probe_reference(bins, count_source = "fragment_midpoint_inward"), tempdir()))
  flagged <- suppressMessages(JumbleCNV:::generate_counts_from_bam(bam, probe_reference(bins), tempdir()))
  expect_identical(inward$count, count_fragment_midpoints(bam, bins, count_source = "fragment_midpoint_inward")$count)
  expect_identical(inward$count_medium, count_fragment_midpoints(bam, bins, count_source = "fragment_midpoint_inward")$count_medium)
  expect_identical(inward$count_source, "fragment_midpoint_inward")
  expect_false("flag" %in% names(inward))
  expect_identical(flagged$count_source, "fragment_midpoint")
  expect_identical(flagged$flag, 2816)
  expect_false(identical(inward$count, flagged$count))
  expect_message(JumbleCNV:::generate_counts_from_bam(bam, probe_reference(bins), tempdir()), "the reference's kind of count")
})

test_that("a run counts the BAM as its reference's kind and refuses counts of the other kind", {
  td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
  if (td == "") td <- "inst/testdata/gene_panel"
  bam <- system.file("extdata", "test_sample.bam", package = "JumbleCNV")
  if (bam == "") bam <- "inst/extdata/test_sample.bam"
  ref <- tempfile(fileext = ".RDS"); saveRDS(as_flagged_kind(readRDS(file.path(td, "reference.RDS"))), ref)
  set.seed(1)
  inward <- suppressMessages(run_jumble(bam, file.path(td, "reference.RDS"), output_dir = tempfile(), annotation_mode = "none"))
  set.seed(1)
  flagged <- suppressMessages(run_jumble(bam, ref, output_dir = tempfile(), annotation_mode = "none"))
  expect_identical(inward$manifest[item == "count_source"]$value, "fragment_midpoint_inward")
  expect_identical(flagged$manifest[item == "count_source"]$value, "fragment_midpoint")
  expect_identical(inward$targets$count, flagged$targets$count)   # every pair of the fixture BAM is flagged and facing
  expect_error(suppressMessages(run_jumble(file.path(td, "samples", "test_sample_1.counts.RDS"), ref,
                                           output_dir = tempfile(), annotation_mode = "none")),
               "kinds are never mixed.*count the BAM file with count_source = \"fragment_midpoint\"")
})
