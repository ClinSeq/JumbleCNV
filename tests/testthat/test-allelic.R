library(testthat)
library(JumbleCNV)

# The allelic pass (R/allelic.R, docs/METHODS.md 5.3): mirroring, the sample's overdispersion, what balanced looks
# like at a depth, breakpoints from imbalance alone with no piece under 5 Mb, and their merge into the log2 segments.

# heterozygous sites with a typical panel geometry: about one site per 500 kb, depth around 1,700 reads,
# allele ratios scattering phi times more than binomial sampling (a normal of that variance, clipped to (0, 1))
make_het <- function(chrom, length_bp, major_share, seed, spacing = 5e5, depth = 1700, phi = 6) {
  set.seed(seed)
  pos <- cumsum(stats::rexp(ceiling(length_bp / spacing) * 2, 1 / spacing))
  pos <- round(pos[pos < length_bp])
  n <- length(pos)
  share <- major_share(pos)                                # the major allele's read share at each position
  side <- sample(c(TRUE, FALSE), n, replace = TRUE)        # which allele is major is unknown: either side
  m <- ifelse(side, share, 1 - share)
  dp <- pmax(20L, round(stats::rlnorm(n, log(depth), 0.5)))
  r <- pmin(0.999, pmax(0.001, stats::rnorm(n, m, sqrt(phi * m * (1 - m) / dp))))
  data.table::data.table(chromosome = as.character(chrom), start = pos, end = pos, allele_ratio = r, DP = dp,
                         AD = round(r * dp), RD = dp - round(r * dp), site_class = "het")
}

test_that("the overdispersion recovers the planted scatter and is 1 for binomial sampling", {
  bal <- make_het(1, 200e6, function(p) rep(0.5, length(p)), seed = 1, phi = 6)
  phi <- JumbleCNV:::allelic_overdispersion(bal)
  expect_gt(phi, 4); expect_lt(phi, 9)
  bin <- make_het(1, 200e6, function(p) rep(0.5, length(p)), seed = 2, phi = 1)
  expect_lt(JumbleCNV:::allelic_overdispersion(bin), 1.5)
  expect_identical(JumbleCNV:::allelic_overdispersion(bal[1:10]), 1)   # too few sites
  # an aneuploid genome: 80 % of the sites imbalanced at several levels; about 1/2 the estimate is far too large,
  # within the (true) segments it recovers the planted scatter
  an <- make_het(1, 200e6, function(p) ifelse(p < 40e6, 0.5, ifelse(p < 100e6, 0.7, ifelse(p < 160e6, 0.6, 0.85))), seed = 20, phi = 6)
  expect_gt(JumbleCNV:::allelic_overdispersion(an), 20)
  segs <- data.table::data.table(chromosome = "1", start_pos = c(0, 40e6, 100e6, 160e6), end_pos = c(40e6 - 1, 100e6 - 1, 160e6 - 1, 200e6))
  phi_seg <- JumbleCNV:::allelic_overdispersion(an, segs)
  expect_gt(phi_seg, 4); expect_lt(phi_seg, 9)
})

test_that("the balanced series is centred on zero at every depth, and imbalance lifts it", {
  bal <- make_het(1, 400e6, function(p) rep(0.5, length(p)), seed = 3, phi = 6)
  s <- JumbleCNV:::allelic_series(data.table::copy(bal), 6)
  expect_true(all(s$major >= 0.5))
  expect_lt(abs(mean(s$imbalance)), 0.004)
  # shallow and deep sites alike
  shallow <- s[DP < stats::quantile(DP, 0.25)]; deep <- s[DP > stats::quantile(DP, 0.75)]
  expect_lt(abs(mean(shallow$imbalance)), 0.01); expect_lt(abs(mean(deep$imbalance)), 0.01)
  # the lift mirroring gives a balanced site at depth 100 and phi 4: 0.5 + 0.798 * sqrt(4 / 400) = 0.58
  one <- JumbleCNV:::allelic_series(data.table::data.table(allele_ratio = 0.5, DP = 100), 4)
  expect_equal(one$balanced_major, 0.5 + sqrt(2 / pi) * 0.1, tolerance = 1e-9)
  loh <- make_het(1, 400e6, function(p) rep(0.6, length(p)), seed = 4, phi = 6)   # tumour fraction 0.2, copy-neutral LOH
  expect_gt(mean(JumbleCNV:::allelic_series(data.table::copy(loh), 6)$imbalance), 0.05)
})

test_that("a copy-neutral LOH of 20 Mb gets two breakpoints at the right places and a balanced genome none", {
  skip_on_cran()
  # 150 Mb chromosome, LOH over 60 to 80 Mb at tumour fraction 0.3 (major share 0.65)
  loh <- make_het(1, 150e6, function(p) ifelse(p >= 60e6 & p <= 80e6, 0.65, 0.5), seed = 5)
  ab <- JumbleCNV:::allelic_breakpoints(loh, sex = NA_character_, nperm = 2000)
  bp <- ab$breakpoints[forced == FALSE]
  expect_identical(nrow(bp), 2L)
  expect_true(bp$lo[1] < 60e6 && bp$hi[1] >= 59e6 && bp$hi[1] <= 61e6)   # the interval straddles the planted edge
  expect_true(bp$lo[2] >= 79e6 && bp$lo[2] <= 81e6 && bp$hi[2] > 80e6)
  expect_true(all(bp$hi > bp$lo))
  bal <- make_het(1, 150e6, function(p) rep(0.5, length(p)), seed = 6)
  expect_identical(nrow(JumbleCNV:::allelic_breakpoints(bal, nperm = 2000)$breakpoints), 0L)
})

test_that("nothing shorter than 5 Mb is segmented, however strong, and a wider event is", {
  skip_on_cran()
  short <- make_het(2, 120e6, function(p) ifelse(p >= 50e6 & p <= 53e6, 0.95, 0.5), seed = 7)   # 3 Mb, near-complete LOH
  bp <- JumbleCNV:::allelic_breakpoints(short, nperm = 2000)$breakpoints[forced == FALSE]
  if (nrow(bp) > 1) for (q in seq_len(nrow(bp) - 1)) expect_gte(bp$lo[q + 1] - bp$hi[q], 5e6)
  wide <- make_het(2, 120e6, function(p) ifelse(p >= 50e6 & p <= 57e6, 0.95, 0.5), seed = 8)    # 7 Mb
  bw <- JumbleCNV:::allelic_breakpoints(wide, nperm = 2000)$breakpoints[forced == FALSE]
  expect_identical(nrow(bw), 2L)
})

test_that("X enters the allelic pass for a female sample only, and the gap rule's cuts are marked forced", {
  skip_on_cran()
  x <- make_het("X", 150e6, function(p) ifelse(p >= 40e6 & p <= 70e6, 0.7, 0.5), seed = 9)
  a <- make_het(1, 50e6, function(p) rep(0.5, length(p)), seed = 10)
  both <- rbind(a, x)
  expect_identical(nrow(JumbleCNV:::allelic_breakpoints(both, sex = "male", nperm = 2000)$breakpoints), 0L)
  expect_identical(nrow(JumbleCNV:::allelic_breakpoints(both, sex = NA_character_, nperm = 2000)$breakpoints), 0L)
  f <- JumbleCNV:::allelic_breakpoints(both, sex = "female", nperm = 2000)$breakpoints
  expect_identical(nrow(f[forced == FALSE]), 2L); expect_identical(unique(f$chromosome), "X")
  # a 20 Mb stretch without sites is a forced cut, not evidence
  gap <- rbind(make_het(3, 40e6, function(p) rep(0.5, length(p)), seed = 11),
               make_het(3, 40e6, function(p) rep(0.5, length(p)), seed = 12)[, start := start + 60e6][, end := start])
  g <- JumbleCNV:::allelic_breakpoints(gap, nperm = 2000)$breakpoints
  expect_identical(nrow(g), 1L); expect_true(g$forced)
})

test_that("allelic breakpoints are merged into the log2 segments without rounding, and coincide with a log2 breakpoint in the same interval", {
  skip_on_cran()
  set.seed(13)
  # 150 Mb chromosome of 1 Mb bins with a flat log2; a copy-neutral LOH from 60 to 80 Mb in the sites
  targets <- data.table::data.table(chromosome = "1", start = seq(1, by = 1e6, length.out = 150), bin = 1:150, is_target = TRUE)
  targets[, end := start + 1e6 - 1]
  targets[, log2 := stats::rnorm(150, 0, 0.1)]
  loh <- make_het(1, 150e6, function(p) ifelse(p >= 60e6 & p <= 80e6, 0.7, 0.5), seed = 14)
  res <- JumbleCNV:::segment_data(targets, alpha = 0.01, snp_table = loh)
  seg <- res$segments
  expect_identical(nrow(seg), 3L)
  expect_identical(seg$bp_source, c("chromosome", "allelic", "allelic"))
  expect_true(is.na(seg$bp_lo[1]))
  # the breakpoint interval is between two consecutive sites, and the segment starts after the last bin whose center
  # lies at or before the interval's middle
  expect_identical(match(seg$bp_hi[2], loh$start) - match(seg$bp_lo[2], loh$start), 1L)
  expect_true(seg$bp_lo[2] < 60e6 && seg$bp_hi[2] > 59e6)
  k <- sum((targets$start + targets$end) / 2 <= (seg$bp_lo[2] + seg$bp_hi[2]) / 2)
  expect_equal(seg$start_pos[2], targets$start[k + 1])
  expect_gt(seg$allelic_imbalance[2], 0.1); expect_lt(abs(seg$allelic_imbalance[1]), 0.03)
  expect_gt(seg$n_het[2], 20)
  expect_identical(res$allelic$n_breakpoints, 2L)
  # a log2 step at the same place: the allelic breakpoint is the same event (source "both"), still 3 segments
  targets2 <- data.table::copy(targets)[start >= 60e6 & start <= 80e6, log2 := log2 - 0.8]
  res2 <- JumbleCNV:::segment_data(targets2, alpha = 0.01, snp_table = loh)
  expect_identical(nrow(res2$segments), 3L)
  expect_identical(res2$segments$bp_source, c("chromosome", "both", "both"))
  # without SNPs the segments carry the columns, with the log2 sources
  res0 <- JumbleCNV:::segment_data(targets2, alpha = 0.01)
  expect_identical(res0$segments$bp_source, c("chromosome", "log2", "log2"))
  expect_null(res0$allelic); expect_identical(res0$segments$n_het, c(0L, 0L, 0L))
})

test_that("the log2 pass cuts at a gap of 5 Mb or more between bin centres", {
  targets <- data.table::data.table(chromosome = "2", start = c(seq(1, by = 1e6, length.out = 40), seq(60e6, by = 1e6, length.out = 40)),
                                    bin = 1:80, is_target = TRUE)
  targets[, end := start + 1e6 - 1]
  set.seed(15); targets[, log2 := stats::rnorm(80, 0, 0.1)]
  seg <- JumbleCNV:::segment_data(targets, alpha = 0.01)$segments
  expect_identical(nrow(seg), 2L)
  expect_identical(seg$bp_source, c("chromosome", "gap"))
  expect_equal(seg$bp_lo[2], targets$end[40]); expect_equal(seg$bp_hi[2], targets$start[41])
})

test_that("one allelic breakpoint confirms at most one breakpoint of the log ratios", {
  # 200 kb bins centred at the given positions; the cuts are set by hand, so only the merge is tested
  merge_with <- function(centres, cuts, lo, hi) {
    t <- data.table::data.table(chromosome = "1", start = centres - 1e5 + 1, end = centres + 1e5, log2 = 0)
    cc <- JumbleCNV:::cbs_cuts(t, alpha = 0.01, nperm = 100)
    src <- ifelse(diff(centres)[cuts] >= JumbleCNV:::SEGMENT_MAX_GAP, "gap", "log2")
    cc$chrom[[1]]$cuts <- data.table::data.table(cut = cuts, lo = t$end[cuts], hi = t$start[cuts + 1], source = src)
    JumbleCNV:::cbs_segments(cc, data.table::data.table(chromosome = "1", lo = lo, hi = hi, forced = FALSE))$segments
  }
  mb <- (1:20) * 1e6
  # two log2 cuts in one interval: only the one nearer its middle
  expect_identical(merge_with(mb, c(8L, 12L), 7.4e6, 12.7e6)$bp_source, c("chromosome", "both", "log2"))
  expect_identical(merge_with(mb, c(8L, 12L), 7.9e6, 13.4e6)$bp_source, c("chromosome", "log2", "both"))
  # a cut in the interval, and another at the bin boundary the breakpoint would take: only the one in the interval
  gapped <- c((1:10) * 1e6, (14:23) * 1e6)
  expect_identical(merge_with(gapped, c(9L, 10L), 9.2e6, 11.9e6)$bp_source, c("chromosome", "both", "log2"))
  # a log2 cut and a gap cut in the interval: the log2 cut, the gap cut keeps "gap"
  gap <- c((1:10) * 1e6, (20:29) * 1e6)
  expect_identical(merge_with(gap, c(8L, 10L), 8e6, 19e6)$bp_source, c("chromosome", "both", "gap"))
  # no cut in the interval but one at its bin boundary: that cut, and no second cut at the same place
  one <- merge_with(mb, 10L, 10.1e6, 10.4e6)
  expect_identical(one$bp_source, c("chromosome", "both"))
  expect_identical(one$nbrOfLoci, c(10L, 10L))
  # no cut in the interval or at its bin boundary: a new cut after the last bin whose center lies at or before the
  # interval's middle (5.35 Mb: after the bin centered at 5 Mb), carrying the interval itself
  new_cut <- merge_with(mb, 15L, 4.3e6, 6.4e6)
  expect_identical(new_cut$bp_source, c("chromosome", "allelic", "log2"))
  expect_identical(new_cut$nbrOfLoci, c(5L, 10L, 5L))
  expect_identical(c(new_cut$bp_lo[2], new_cut$bp_hi[2]), c(4.3e6, 6.4e6))
  # a gap cut alone in the interval, or at its bin boundary: the gap cut, which keeps "gap" and its own bounds
  only_gap <- merge_with(gap, 10L, 8e6, 19e6)
  expect_identical(only_gap$bp_source, c("chromosome", "gap"))
  at_gap <- merge_with(c((1:10) * 1e6, (17:26) * 1e6), 10L, 10.15e6, 10.9e6)
  expect_identical(at_gap$bp_source, c("chromosome", "gap"))
  expect_equal(at_gap$bp_lo[2], 10.1e6)
})
