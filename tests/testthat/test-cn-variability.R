library(testthat)
library(JumbleCNV)

# Within-arm copy-number variability (compute_cn_variability(); docs/METHODS.md 6.5): continuous, length-weighted
# areas on the 5 Mb bins of the copy-number features. Synthetic profiles on 1 Mb tiles with known events.

flat_targets <- function(genome = "hg19") {
  arms <- JumbleCNV:::get_chrom_arms(genome)
  ch <- arms[, .(end = max(end)), by = chromosome]
  data.table::rbindlist(lapply(seq_len(nrow(ch)), function(i) {
    st <- seq(0, ch$end[i] - 1e6, by = 1e6)
    data.table::data.table(chromosome = ch$chromosome[i], start = st + 1, end = st + 1e6, log2 = 0, segment = i)
  }))
}
mb_point <- function(t) round((t$start + t$end) / 2e6) * 1e6          # the 1 Mb position the binning assigns
plant <- function(t, chrom, from, to, value, seg_id) {                 # set the tiles whose 1 Mb point is in [from, to]
  t <- data.table::copy(t)
  i <- which(t$chromosome == chrom & mb_point(t) >= from & mb_point(t) <= to)
  t[i, `:=`(log2 = value, segment = seg_id)]
  t
}
q_bins <- function(t, which_arm) {
  b <- JumbleCNV:::cn_feature_bins(t, snps = NULL, genome = "hg19")
  b[b$arm == which_arm]
}

test_that("a flat profile has no variability", {
  v <- JumbleCNV:::compute_cn_variability(flat_targets(), genome = "hg19")
  expect_equal(unlist(v[, .(var_gain, var_loss, var_focal_gain, var_focal_loss)]), c(var_gain = 0, var_loss = 0, var_focal_gain = 0, var_focal_loss = 0))
  expect_identical(c(v$bin_mb, v$trend_mb), c(5, 25))
  expect_gt(v$n_bins, 500)
})

test_that("a broad within-arm loss gives length x amplitude and no focal part", {
  t <- flat_targets(); b <- q_bins(t, "1q")
  lost <- plant(t, "1", b$start[5], b$end[10], -0.5, 1001)              # six 5 Mb bins
  v <- JumbleCNV:::compute_cn_variability(lost, genome = "hg19")
  expect_equal(v$var_loss, 6 * 5 * 0.5)
  expect_equal(v$var_gain, 0)
  expect_equal(v$var_focal_loss, 0)                                     # longer than the 25 Mb trend follows
  half <- JumbleCNV:::compute_cn_variability(plant(t, "1", b$start[5], b$end[10], -0.25, 1001), genome = "hg19")
  expect_equal(half$var_loss, v$var_loss / 2)                           # linear in the amplitude
})

test_that("a short event is focal, in gains and in losses", {
  t <- flat_targets(); b <- q_bins(t, "2q")
  v <- JumbleCNV:::compute_cn_variability(plant(t, "2", b$start[8], b$end[9], -0.5, 1002), genome = "hg19")
  expect_equal(v$var_loss, 2 * 5 * 0.5)
  expect_equal(v$var_focal_loss, 2 * 5 * 0.5)
  g <- JumbleCNV:::compute_cn_variability(plant(t, "2", b$start[8], b$end[9], 0.3, 1002), genome = "hg19")
  expect_equal(c(g$var_gain, g$var_focal_gain, g$var_loss), c(3, 3, 0))
})

test_that("a whole-arm change is absorbed by the arm's level", {
  t <- flat_targets(); a <- JumbleCNV:::get_chrom_arms("hg19")[arm == "1p"]
  v <- JumbleCNV:::compute_cn_variability(plant(t, "1", a$start, a$end + 1e6, 0.5, 1003), genome = "hg19")
  expect_equal(unlist(v[, .(var_gain, var_loss, var_focal_gain, var_focal_loss)]), c(var_gain = 0, var_loss = 0, var_focal_gain = 0, var_focal_loss = 0))
})

test_that("densely targeted regions weigh no more than their length", {
  t <- flat_targets(); b <- q_bins(t, "3q")
  sparse <- plant(t, "3", b$start[4], b$end[7], -0.4, 1004)
  dense_part <- sparse[chromosome == "3" & mb_point(sparse) >= b$start[4] & mb_point(sparse) <= b$end[7]]
  dense <- data.table::rbindlist(lapply(seq_len(nrow(dense_part)), function(i) {
    r <- dense_part[i]; st <- seq(r$start, r$end - 1e5 + 1, by = 1e5)       # ten 100 kb targets per tile
    data.table::data.table(chromosome = r$chromosome, start = st, end = st + 1e5 - 1, log2 = r$log2, segment = r$segment)
  }))
  dense <- rbind(sparse[!(chromosome == "3" & mb_point(sparse) >= b$start[4] & mb_point(sparse) <= b$end[7])], dense)
  expect_equal(JumbleCNV:::compute_cn_variability(dense, genome = "hg19"),
               JumbleCNV:::compute_cn_variability(sparse, genome = "hg19"))
})

test_that("the variability measures use the shared binning unchanged", {
  t <- plant(flat_targets(), "1", 150e6, 180e6, -0.5, 1005)
  bins <- JumbleCNV:::cn_feature_bins(t, snps = NULL, genome = "hg19")
  v <- JumbleCNV:::compute_cn_variability(t, genome = "hg19")
  measured <- bins[chromosome %in% c(1:22, "X")][, if (.N >= 3) .SD, by = arm]
  expect_equal(v$n_bins, nrow(measured))
  expect_gt(v$var_loss, 0)
})

test_that("an arm with fewer than three bins is not measured", {
  t <- flat_targets()
  b <- JumbleCNV:::cn_feature_bins(t, snps = NULL, genome = "hg19")[chromosome %in% c(1:22, "X")]
  per_arm <- b[, .N, by = arm]
  two <- per_arm[N == 2]$arm
  expect_true(length(two) >= 1)                                   # 18p on hg19
  short <- b[arm %in% per_arm[N < 3]$arm]
  first <- b[arm == two[1]][1]
  planted <- plant(t, first$chromosome, first$start, first$end, 0.5, 2001)   # a breakpoint between the arm's two bins
  v <- JumbleCNV:::compute_cn_variability(planted, genome = "hg19")
  expect_equal(unlist(v[, .(var_gain, var_loss, var_focal_gain, var_focal_loss)]),
               c(var_gain = 0, var_loss = 0, var_focal_gain = 0, var_focal_loss = 0))
  expect_identical(v$n_bins, nrow(b) - nrow(short))
})

test_that("a planted one-copy loss at a known tumour fraction gives the area the fraction implies", {
  t <- flat_targets(); b <- q_bins(t, "3q")
  for (f in c(0.1, 0.3, 0.6, 0.9)) {
    amplitude <- log2(1 - f / 2)                                        # one copy of two lost in a fraction f of the DNA
    v <- JumbleCNV:::compute_cn_variability(plant(t, "3", b$start[3], b$end[10], amplitude, 1010), genome = "hg19")
    expect_equal(v$var_loss, 8 * 5 * abs(amplitude), info = paste("fraction", f))
    expect_equal(v$var_gain, 0)
  }
})

test_that("the arms measured are counted against the arms the build allows, the same on both builds", {
  t <- flat_targets()
  b <- JumbleCNV:::cn_feature_bins(t, snps = NULL, genome = "hg19")[chromosome %in% c(1:22, "X")]
  from_bins <- sort(b[, .N, by = arm][N >= 3]$arm)
  expect_identical(sort(JumbleCNV:::measurable_arms("hg19")), from_bins)   # the arithmetic matches the binning
  expect_identical(length(JumbleCNV:::measurable_arms("hg38")), length(from_bins))
  expect_false(any(c("13p", "14p", "15p", "18p", "21p", "22p") %in% JumbleCNV:::measurable_arms("hg38")))
  v <- JumbleCNV:::compute_cn_variability(t, genome = "hg19")
  expect_identical(c(v$n_arms, v$arms_measurable), c(length(from_bins), length(from_bins)))
  # an assay with no bins on chromosome 5 measures two arms fewer
  v5 <- JumbleCNV:::compute_cn_variability(t[chromosome != "5"], genome = "hg19")
  expect_identical(v5$n_arms, length(from_bins) - 2L)
})

test_that("with no arm of three bins the areas are missing, not zero, and so is the score", {
  t <- flat_targets()
  areas <- c("var_gain", "var_loss", "var_focal_gain", "var_focal_loss")
  flat <- JumbleCNV:::compute_cn_variability(t, genome = "hg19")
  expect_false(anyNA(unlist(flat[, areas, with = FALSE])))
  cases <- list(two_bins = t[chromosome == "3"][150:154], short_arm = t[chromosome == "18" & end <= 17e6],
                empty = t[0], all_missing = data.table::copy(t)[, log2 := NA_real_])
  for (nm in names(cases)) {
    expect_warning(v <- JumbleCNV:::compute_cn_variability(cases[[nm]], genome = "hg19"), "No chromosome arm", info = nm)
    expect_true(all(is.na(unlist(v[, areas, with = FALSE]))), info = nm)
    expect_identical(c(v$n_bins, v$n_arms, v$arms_measurable), c(0L, 0L, flat$arms_measurable), info = nm)
    sc <- compute_jumble_hrd(v, fractions = c(0.3, 0.9))
    expect_true(all(is.na(unlist(sc[, jumble_hrd_cancer_types(), with = FALSE]))), info = nm)
  }
})
