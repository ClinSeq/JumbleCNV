library(testthat)
library(JumbleCNV)

# The fragment-midpoint counter (R/count_fragments.R) must reproduce exactly what every released version counted
# through bamsignals::bamCount(paired.end = "midpoint"), or counts files and references stop being comparable. The
# rule table below was established black-box against bamsignals 1.34.0 (one constructed pair per row);
# the expectations are hard-coded so the test needs no bamsignals. When bamsignals is installed, the same probes and
# random BAMs are also compared with it directly.

probe_bins <- GenomicRanges::GRanges("1", IRanges::IRanges(c(1001, 1201, 5001, 100001), c(1200, 1400, 6000, 101000)))
count_probe <- function(records, bins = probe_bins, ...) {
  bam <- write_probe_bam(records)
  count_fragment_midpoints(bam, bins, tlen_windows = list(count = c(0, 1000), short = c(0, 150), medium = c(0, 300)),
                           count_source = "fragment_midpoint", ...)
}
old_counter <- function(bam, bins, window = NULL) {
  if (is.null(window)) bamsignals::bamCount(bam, bins, paired.end = "midpoint", mapq = 20, filteredFlag = 2816, verbose = FALSE)
  else bamsignals::bamCount(bam, bins, paired.end = "midpoint", mapq = 20, filteredFlag = 2816, tlenFilter = window, verbose = FALSE)
}

# name, records, expected count per bin (A [1001,1200], B [1201,1400], C [5001,6000], far [100001,101000])
rule_table <- list(
  list("forward first read, even tlen, midpoint 1200 at the end of A", sam_pair("a", 1100, 200), c(1, 0, 0, 0)),
  list("forward first read, odd tlen, midpoint 1200", sam_pair("b", 1100, 201), c(1, 0, 0, 0)),
  list("reverse first read, even tlen, midpoint 1200 moves to 1199", sam_pair("c", 1100, 200, "rev"), c(1, 0, 0, 0)),
  list("reverse first read, odd tlen, midpoint 1200", sam_pair("c2", 1100, 201, "rev"), c(1, 0, 0, 0)),
  list("forward first read, even tlen, midpoint 1001 at the start of A", sam_pair("o1", 901, 200), c(1, 0, 0, 0)),
  list("forward first read, odd tlen, midpoint 1001", sam_pair("o2", 901, 201), c(1, 0, 0, 0)),
  list("reverse first read, even tlen, midpoint 1001 moves to 1000: outside A", sam_pair("o3", 901, 200, "rev"), c(0, 0, 0, 0)),
  list("forward first read, midpoint 1000: outside A", sam_pair("o4", 900, 200), c(0, 0, 0, 0)),
  list("read 102 bp left of C, midpoint inside C", sam_pair("d", 4800, 450), c(0, 0, 1, 0)),
  list("read 300 bp left of the far bin, midpoint inside", sam_pair("e", 99600, 1000), c(0, 0, 0, 1)),
  list("reverse first read 300 bp right of the far bin, midpoint inside", sam_pair("e2", 100100, 1000, "rev"), c(0, 0, 0, 1)),
  list("read 401 bp away, tlen 1000", c(sam_record("e3", 99, 99501, pnext = 100401, tlen = 1000)), c(0, 0, 0, 1)),
  list("tlen 1001 exceeds the count window", sam_pair("f", 99600, 1001), c(0, 0, 0, 0)),
  list("first read MAPQ 19 dropped", sam_pair("h1", 5100, 200, mapq1 = 19), c(0, 0, 0, 0)),
  list("first read MAPQ 20 kept", sam_pair("h2", 5100, 200, mapq1 = 20), c(0, 0, 1, 0)),
  list("first read MAPQ 255 kept", c(sam_record("s", 99, 5100, mapq = 255, pnext = 5200, tlen = 200)), c(0, 0, 1, 0)),
  list("mate MAPQ 0 irrelevant", sam_pair("h3", 5100, 200, mapq2 = 0), c(0, 0, 1, 0)),
  list("reverse first read, mate MAPQ 19 irrelevant", sam_pair("x", 5100, 200, "rev", mapq2 = 19), c(0, 0, 1, 0)),
  list("QC-fail bit alone: counted", sam_pair("i1", 5100, 200, add1 = 512), c(0, 0, 1, 0)),
  list("duplicate bit alone: counted", sam_pair("i2", 5100, 200, add1 = 1024), c(0, 0, 1, 0)),
  list("secondary bit alone: counted", sam_pair("i3", 5100, 200, add1 = 256), c(0, 0, 1, 0)),
  list("supplementary bit alone: counted", sam_pair("i4", 5100, 200, add1 = 2048), c(0, 0, 1, 0)),
  list("QC-fail and duplicate: counted", sam_pair("i6", 5100, 200, add1 = 1536), c(0, 0, 1, 0)),
  list("all bits of 2816: dropped", sam_pair("i5", 5100, 200, add1 = 2816), c(0, 0, 0, 0)),
  list("mate flagged duplicate: irrelevant", sam_pair("i7", 5100, 200, add2 = 1024), c(0, 0, 1, 0)),
  list("mate carries all of 2816: irrelevant", sam_pair("i8", 5100, 200, add2 = 2816), c(0, 0, 1, 0)),
  list("not a proper pair: dropped", c(sam_record("j", 97, 5100, pnext = 5200, tlen = 200), sam_record("j", 145, 5200, pnext = 5100, tlen = -200)), c(0, 0, 0, 0)),
  list("unpaired read: dropped", sam_record("k", 0, 5100), c(0, 0, 0, 0)),
  list("mate unmapped without proper-pair bit: dropped", sam_record("m", 73, 5100, pnext = 5100, tlen = 0), c(0, 0, 0, 0)),
  list("proper-pair bit with mate unmapped, tlen 0: counted at its position", sam_record("m2", 75, 5100, pnext = 5100, tlen = 0), c(0, 0, 1, 0)),
  list("proper pair with tlen 0: counted at its position", c(sam_record("n", 99, 5100, pnext = 5100, tlen = 0), sam_record("n", 147, 5100, pnext = 5100, tlen = 0)), c(0, 0, 1, 0)),
  list("read spanning A and B, midpoint 1200: A only", sam_pair("t", 1150, 101), c(1, 0, 0, 0)),
  list("mate position field irrelevant", c(sam_record("u", 99, 5100, pnext = 4000, tlen = 200), sam_record("u", 147, 5200, pnext = 5100, tlen = -200)), c(0, 0, 1, 0)),
  list("first read without its mate record: counted", sam_pair("v", 5100, 200)[1], c(0, 0, 1, 0)),
  list("mate record alone: not counted", sam_pair("w", 5100, 200)[2], c(0, 0, 0, 0)),
  list("both records first-in-pair: both counted", c(sam_record("y", 99, 5100, pnext = 5200, tlen = 200), sam_record("y", 83, 5200, pnext = 5100, tlen = -200)), c(0, 0, 2, 0)),
  list("forward first read with negative tlen (outie): fragment starts at its position", c(sam_record("p1", 99, 1150, pnext = 1050, tlen = -200), sam_record("p1", 147, 1050, pnext = 1150, tlen = 200)), c(0, 1, 0, 0)),
  list("reverse first read with positive tlen: fragment starts at alignment end - |tlen| + 1", c(sam_record("p2", 83, 1150, pnext = 1250, tlen = 200), sam_record("p2", 163, 1250, pnext = 1150, tlen = -200)), c(1, 0, 0, 0)),
  list("reverse first read, trailing soft clip: alignment end from the CIGAR", sam_record("q1", 83, 1200, cigar = "50M50S", pnext = 1150, tlen = -100), c(1, 0, 0, 0)),
  list("reverse first read, deletion in the CIGAR counts towards the alignment end", sam_record("q3", 83, 1200, cigar = "40M20D60M", pnext = 1120, tlen = -200), c(0, 1, 0, 0)),
  list("reverse first read, leading soft clip", sam_record("q4", 83, 1200, cigar = "30S70M", pnext = 1120, tlen = -150), c(1, 0, 0, 0)),
  list("forward first read, tlen 2", sam_record("z", 99, 1199, pnext = 1199, tlen = 2, cigar = "2M"), c(1, 0, 0, 0)),
  list("reverse first read, tlen 2", sam_record("z2", 83, 1200, pnext = 1200, tlen = -2, cigar = "2M"), c(1, 0, 0, 0))
)

test_that("the counter follows the documented rule table", {
  for (row in rule_table) {
    got <- count_probe(row[[2]])$count
    expect_equal(as.integer(got), as.integer(row[[3]]), info = row[[1]])
  }
})

test_that("template-length windows are inclusive at both ends and apply to |tlen|", {
  bins <- probe_bins
  for (tl in c(150, 151, 300, 301, 1000, 1001, 0)) {
    got <- count_probe(sam_pair("g", 5100, tl))
    expect_equal(got$count[3], as.integer(tl <= 1000), info = paste("count", tl))
    expect_equal(got$short[3], as.integer(tl <= 150), info = paste("short", tl))
    expect_equal(got$medium[3], as.integer(tl <= 300), info = paste("medium", tl))
  }
})

test_that("bins may overlap, come in any order and lie on several chromosomes; an unknown chromosome is an error", {
  bam <- write_probe_bam(c(sam_pair("s", 5100, 200), sam_pair("s2", 5100, 200, chrom = "2")))
  overlapping <- GenomicRanges::GRanges("1", IRanges::IRanges(c(5001, 5150), c(6000, 5300)))
  expect_equal(count_fragment_midpoints(bam, overlapping)$count, c(1L, 1L))
  unsorted <- GenomicRanges::GRanges(c("2", "1", "1"), IRanges::IRanges(c(5001, 100001, 5001), c(6000, 101000, 6000)))
  expect_equal(count_fragment_midpoints(bam, unsorted)$count, c(1L, 0L, 1L))
  expect_error(count_fragment_midpoints(bam, GenomicRanges::GRanges("3", IRanges::IRanges(1, 1000))), "chromosome 3 not present")
})

test_that("generate_counts on the fixture BAM reproduces the baseline counts exactly", {
  bam <- system.file("extdata", "test_sample.bam", package = "JumbleCNV")
  if (bam == "") bam <- "inst/extdata/test_sample.bam"
  skip_if(!file.exists(bam), "Fixture BAM not found")
  golden <- testthat::test_path("baseline", "counts_panel.tsv")
  bed <- system.file("testdata", "gene_panel", "synthetic_panel.bed", package = "JumbleCNV")
  if (bed == "") bed <- "inst/testdata/gene_panel/synthetic_panel.bed"
  counts <- generate_counts(bam, target_bed = bed)
  g <- data.table::fread(golden)
  expect_identical(as.integer(counts$count), g$count)
  expect_identical(as.integer(counts$count_short), g$count_short)
  expect_identical(as.integer(counts$count_medium), g$count_medium)
})

test_that("the counter equals bamsignals on the rule-table probes and on random BAMs", {
  skip_if_not_installed("bamsignals")
  for (row in rule_table) {
    bam <- write_probe_bam(row[[2]])
    expect_equal(count_fragment_midpoints(bam, probe_bins, count_source = "fragment_midpoint")$count,
                 as.integer(old_counter(bam, probe_bins)), info = row[[1]])
  }
  for (seed in 1:3) {
    bam <- write_probe_bam(random_probe_records(1500, seed))
    bins <- random_probe_bins(seed + 100)
    new <- count_fragment_midpoints(bam, bins, count_source = "fragment_midpoint")
    expect_identical(new$count, as.integer(old_counter(bam, bins)), info = paste("seed", seed))
    expect_identical(new$count_short, as.integer(old_counter(bam, bins, c(0, 150))), info = paste("seed", seed))
    expect_identical(new$count_medium, as.integer(old_counter(bam, bins, c(0, 300))), info = paste("seed", seed))
  }
})

test_that("the reference width of a CIGAR string counts M, D, N, = and X", {
  cigar <- c("100M", "50M50S", "30S70M", "40M20D60M", "45M10I45M", "10H90M", "5S10=2X3=80M", "20M1000N80M", "3M2P1I4M", "*", "1M")
  expect_identical(cigar_reference_width(cigar), c(100L, 50L, 70L, 120L, 90L, 90L, 95L, 1100L, 7L, NA, 1L))
})
