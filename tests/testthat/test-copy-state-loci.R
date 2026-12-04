library(testthat)
library(JumbleCNV)

# The copy-state loci drawn on the depth against allele-ratio panels (R/plot.R): exact curves for a normal of two
# copies and a sample centred on its modal copy number (2, 3 or 4), so a reader can place a sample's clusters and read
# the fraction. Nothing is estimated.

test_that("the loci are the exact depth and allele ratio of each state at each fraction", {
  loci <- copy_state_loci()
  expect_setequal(unique(loci$modal_copies), c(2, 3, 4))
  expect_setequal(unique(loci[modal_copies == 2]$state), c("1+0", "2+0", "2+1", "3+0", "3+1", "4+0"))
  expect_setequal(unique(loci[modal_copies == 4]$state), c("1+0", "2+1", "3+0", "3+1", "4+0", "4+1"))
  f <- 0.4
  at <- function(st, psi = 2) loci[modal_copies == psi & state == st & abs(fraction - f) < 1e-9]
  expect_equal(at("2+0")$depth, 1)                       # copy-neutral LOH leaves the depth unchanged
  expect_equal(at("2+0")$maf, (1 + f) / 2)               # and reads the fraction on the panel's secondary axis
  expect_equal(at("1+0")$depth, 1 - f / 2)
  expect_equal(at("1+0")$maf, 1 / (2 - f))
  expect_equal(at("2+1")$depth, 1 + f / 2)
  expect_equal(at("2+1")$maf, (1 + f) / (2 + f))
  # a triploid sample is centred on its three copies: 2+1 sits at depth 1, one copy at (2 - f) / (2 + f)
  expect_equal(at("2+1", 3)$depth, 1)
  expect_equal(at("2+1", 3)$maf, (1 + f) / (2 + f))
  expect_equal(at("1+0", 3)$depth, (2 - f) / (2 + f))
  expect_equal(at("4+0", 4)$depth, 1)
  expect_equal(at("4+0", 4)$maf, (1 + 3 * f) / (2 + 2 * f))
  # at fraction 0 every state is the normal: depth 1, ratio one half
  expect_true(all(abs(loci[fraction == 0]$depth - 1) < 1e-12 & abs(loci[fraction == 0]$maf - 0.5) < 1e-12))
})

test_that("the loci layers are added to a panel and the sweep marks a supplied fraction", {
  base <- ggplot2::ggplot(data.frame(x = 1, y = 0.6), ggplot2::aes(x, y)) + ggplot2::geom_point()
  p <- add_copy_state_loci(base)
  expect_s3_class(p, "ggplot")
  expect_equal(length(p$layers), 4)                      # the point, the curves, the ticks, the labels
  tab <- compute_jumble_hrd(data.table::data.table(var_gain = 120, var_loss = 90, var_focal_gain = 20, var_focal_loss = 15))
  expect_false(any(vapply(plot_jumble_hrd(tab)$layers, function(l) inherits(l$geom, "GeomVline"), logical(1))))
  tab[, at_supplied_fraction := abs(fraction - 0.4) < 1e-9]
  marked <- plot_jumble_hrd(tab)
  expect_true(any(vapply(marked$layers, function(l) inherits(l$geom, "GeomVline"), logical(1))))
})

test_that("plot_jumble_hrd checks the score table before plotting", {
  old <- data.table::data.table(fraction = c(0.3, 0.6), transitions = 4, local_gain = 1, predicted_gis = 0.2, custom_HRD = NA)
  expect_error(plot_jumble_hrd(old), "0.6 feature table")
  expect_error(plot_jumble_hrd(data.frame(x = 1)), "not a JumbleHRD score table")
  v <- data.table::data.table(var_gain = 120, var_loss = 90, var_focal_gain = 20, var_focal_loss = 15)
  scores <- compute_jumble_hrd(v, fractions = c(0.3, 0.6))
  expect_identical(JumbleCNV:::check_hrd_score_table(scores), data.table::as.data.table(scores))
  expect_s3_class(plot_jumble_hrd(scores), "ggplot")
})
