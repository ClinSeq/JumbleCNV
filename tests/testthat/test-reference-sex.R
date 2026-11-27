library(testthat)
library(JumbleCNV)

# A reference of men and women differs about twofold on chrX. The reference's variance filter must not read that as
# noise (it dropped nearly every X bin up to 0.7); it still drops a noisy X bin, and autosomes are filtered as before.

test_that("chrX bins survive a mixed-sex reference and a noisy X bin is still dropped", {
  set.seed(13)
  n_auto <- 300; n_x <- 60
  samples <- paste0("ref_", 1:6); male <- c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE)
  base <- c(runif(n_auto, 800, 1200), runif(n_x, 800, 1200))
  chrom <- c(rep("1", n_auto), rep("X", n_x))
  tg <- data.table::rbindlist(lapply(seq_along(samples), function(k) {
    lib <- c(0.8, 1.0, 1.2, 0.9, 1.1, 1.0)[k]
    dose <- ifelse(chrom == "X" & male[k], 0.5, 1)
    data.table::data.table(sample = samples[k], bin = seq_along(base), chromosome = chrom, is_target = TRUE,
                           count = stats::rpois(length(base), base * lib * dose))
  }))
  noisy <- n_auto + 1
  tg[bin == noisy, count := as.integer(count * c(0.2, 3, 0.3, 2.5, 0.25, 2.8))]
  kept <- unique(JumbleCNV:::filter_bins_by_coverage(tg)$bin)
  x_bins <- (n_auto + 1):(n_auto + n_x)
  expect_gte(sum(x_bins %in% kept), n_x - 5)
  expect_false(noisy %in% kept)
  # autosomes: the rule as before (raw spread against three times the median spread over all bins)
  sds <- tg[, .(s = sd(count)), by = bin]
  old_auto <- sds[bin <= n_auto & s <= 3 * median(s)]$bin
  expect_setequal(kept[kept <= n_auto], old_auto)
})
