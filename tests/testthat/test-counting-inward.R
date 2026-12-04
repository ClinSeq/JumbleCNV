library(testthat)
library(JumbleCNV)

# The "fragment_midpoint_inward" counter (R/count_fragments.R): a fragment is a first-in-pair record whose read and
# mate are mapped to one chromosome and face each other; the aligner's proper-pair bit is not read. One constructed
# pair per row, on the bins of test-counting.R.

inward_bins <- GenomicRanges::GRanges("1", IRanges::IRanges(c(1001, 1201, 5001, 100001), c(1200, 1400, 6000, 101000)))
count_inward <- function(records, ...) {
  bam <- write_probe_bam(records)
  count_fragment_midpoints(bam, inward_bins, tlen_windows = list(count = c(0, 1000), short = c(0, 150), medium = c(0, 300)),
                           count_source = "fragment_midpoint_inward", ...)
}
# a facing pair without the proper-pair bit: forward read at `p`, template length `tlen`
unflagged_pair <- function(name, p, tlen, first = c("fwd", "rev"), ...) {
  first <- match.arg(first)
  q <- p + tlen - 100
  if (first == "fwd") c(sam_record(name, 97, p, pnext = q, tlen = tlen, ...), sam_record(name, 145, q, pnext = p, tlen = -tlen, ...))
  else c(sam_record(name, 161, p, pnext = q, tlen = tlen, ...), sam_record(name, 81, q, pnext = p, tlen = -tlen, ...))
}

# name, records, expected count per bin (A [1001,1200], B [1201,1400], C [5001,6000], far [100001,101000])
inward_table <- list(
  list("facing pair with the proper-pair bit: counted", sam_pair("a1", 5100, 200), c(0, 0, 1, 0)),
  list("facing pair without the proper-pair bit: counted", unflagged_pair("a2", 5100, 200), c(0, 0, 1, 0)),
  list("reverse first read without the bit: counted", unflagged_pair("a3", 5100, 200, "rev"), c(0, 0, 1, 0)),
  list("600 bp pair without the bit: counted", unflagged_pair("a4", 5100, 600), c(0, 0, 1, 0)),
  list("1000 bp pair without the bit: counted in the far bin", unflagged_pair("a5", 99600, 1000), c(0, 0, 0, 1)),
  list("tlen 1001 exceeds the count window", unflagged_pair("a6", 99600, 1001), c(0, 0, 0, 0)),
  list("forward first read, even tlen, midpoint 1200 at the end of A", unflagged_pair("m1", 1100, 200), c(1, 0, 0, 0)),
  list("reverse first read, even tlen, midpoint 1200 moves to 1199", unflagged_pair("m2", 1100, 200, "rev"), c(1, 0, 0, 0)),
  list("reverse first read, even tlen, midpoint 1001 moves to 1000: outside A", unflagged_pair("m3", 901, 200, "rev"), c(0, 0, 0, 0)),
  list("mate on another chromosome: dropped", sam_record("c1", 97, 5100, pnext = 5200, tlen = 200, rnext = "2"), c(0, 0, 0, 0)),
  list("both reads on the forward strand: dropped", sam_record("s1", 65, 5100, pnext = 5200, tlen = 200), c(0, 0, 0, 0)),
  list("both reads on the reverse strand: dropped", sam_record("s2", 113, 5200, pnext = 5100, tlen = -200), c(0, 0, 0, 0)),
  list("reads facing away, forward first read with negative tlen: dropped", sam_record("o1", 97, 5200, pnext = 5100, tlen = -200), c(0, 0, 0, 0)),
  list("reads facing away with the proper-pair bit: dropped", sam_record("o2", 99, 5200, pnext = 5100, tlen = -200), c(0, 0, 0, 0)),
  list("reverse first read with positive tlen: dropped", sam_record("o3", 81, 5100, pnext = 5200, tlen = 200), c(0, 0, 0, 0)),
  list("template length 0: dropped", sam_record("z1", 99, 5100, pnext = 5100, tlen = 0), c(0, 0, 0, 0)),
  list("mate unmapped: dropped", sam_record("u1", 73, 5100, pnext = 5100, tlen = 0), c(0, 0, 0, 0)),
  list("mate unmapped with the proper-pair bit: dropped", sam_record("u2", 75, 5100, pnext = 5100, tlen = 0), c(0, 0, 0, 0)),
  list("unpaired read: dropped", sam_record("u3", 0, 5100), c(0, 0, 0, 0)),
  list("secondary record: dropped", sam_pair("f1", 5100, 200, add1 = 256), c(0, 0, 0, 0)),
  list("supplementary record: dropped", sam_pair("f2", 5100, 200, add1 = 2048), c(0, 0, 0, 0)),
  list("duplicate bit: counted", sam_pair("f3", 5100, 200, add1 = 1024), c(0, 0, 1, 0)),
  list("QC-fail bit: counted", sam_pair("f4", 5100, 200, add1 = 512), c(0, 0, 1, 0)),
  list("mate secondary: irrelevant", sam_pair("f5", 5100, 200, add2 = 256), c(0, 0, 1, 0)),
  list("first read MAPQ 19: dropped", sam_pair("q1", 5100, 200, mapq1 = 19), c(0, 0, 0, 0)),
  list("first read MAPQ 20: kept", sam_pair("q2", 5100, 200, mapq1 = 20), c(0, 0, 1, 0)),
  list("mate MAPQ 0: irrelevant", sam_pair("q3", 5100, 200, mapq2 = 0), c(0, 0, 1, 0)),
  list("first read without its mate record: counted", unflagged_pair("r1", 5100, 200)[1], c(0, 0, 1, 0)),
  list("mate record alone: not counted", unflagged_pair("r2", 5100, 200)[2], c(0, 0, 0, 0))
)

test_that("the inward counter follows its rule table", {
  for (row in inward_table) {
    got <- count_inward(row[[2]])$count
    expect_equal(as.integer(got), as.integer(row[[3]]), info = row[[1]])
  }
})

test_that("no flag mask is applied, a mask given warns, and the windows are inclusive", {
  expect_equal(count_inward(sam_pair("x", 5100, 200, add1 = 512))$count[3], 1L)
  expect_warning(got <- count_inward(sam_pair("x", 5100, 200, add1 = 512), flag_mask = 512), "not applied")
  expect_equal(got$count[3], 1L)
  for (tl in c(150, 151, 300, 301, 1000, 1001)) {
    got <- count_inward(unflagged_pair("g", 5100, tl))
    expect_equal(got$count[3], as.integer(tl <= 1000), info = paste("count", tl))
    expect_equal(got$short[3], as.integer(tl <= 150), info = paste("short", tl))
    expect_equal(got$medium[3], as.integer(tl <= 300), info = paste("medium", tl))
  }
})

test_that("where the proper-pair bit is lost the inward count keeps the pair and the flagged count loses it", {
  records <- c(sam_pair("p1", 5100, 200), unflagged_pair("p2", 5100, 450), unflagged_pair("p3", 5100, 700))
  bam <- write_probe_bam(records)
  inward <- count_fragment_midpoints(bam, inward_bins)
  flagged <- count_fragment_midpoints(bam, inward_bins, count_source = "fragment_midpoint")
  expect_equal(inward$count[3], 3L); expect_equal(inward$count_medium[3], 1L)
  expect_equal(flagged$count[3], 1L); expect_equal(flagged$count_medium[3], 1L)
})

test_that("both kinds give the same counts on the fixture BAM, and generate_counts names the kind", {
  bam <- system.file("extdata", "test_sample.bam", package = "JumbleCNV")
  if (bam == "") bam <- "inst/extdata/test_sample.bam"
  skip_if(!file.exists(bam), "Fixture BAM not found")
  bed <- system.file("testdata", "gene_panel", "synthetic_panel.bed", package = "JumbleCNV")
  if (bed == "") bed <- "inst/testdata/gene_panel/synthetic_panel.bed"
  inward <- generate_counts(bam, target_bed = bed)
  flagged <- generate_counts(bam, target_bed = bed, count_source = "fragment_midpoint")
  for (f in c("count", "count_short", "count_medium")) expect_identical(inward[[f]], flagged[[f]], info = f)
  expect_gt(sum(inward$count), 0)
  expect_identical(inward$count_source, "fragment_midpoint_inward")
  expect_identical(flagged$count_source, "fragment_midpoint")
  expect_identical(flagged$flag, 2816)
  expect_false("flag" %in% names(inward))
  expect_identical(formals(generate_counts)$count_source, formals(count_fragment_midpoints)$count_source)
  expect_error(generate_counts(bam, target_bed = bed, count_source = "other"), "should be one of")
})
