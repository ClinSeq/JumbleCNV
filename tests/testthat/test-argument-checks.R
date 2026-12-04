library(testthat)
library(JumbleCNV)

# Arguments that would otherwise be ignored or misread: run_jumble()'s unused arguments and correction, the
# fragment-length windows, the indices of a model forest and the input of the JumbleHRD score.

test_that("run_jumble warns on unused arguments and refuses an unknown correction", {
  td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
  if (td == "") td <- "inst/testdata/gene_panel"
  expect_warning(
    expect_error(run_jumble(file.path(td, "samples", "test_sample_2.counts.RDS"), file.path(td, "reference.RDS"),
                            output_dir = tempfile(), correction = "huber", alpha = 0.01), "should be one of"),
    "not used by run_jumble\\(\\): alpha")
})

test_that("fragment-length windows need unique names and finite, ordered bounds", {
  bam <- write_probe_bam(random_probe_records(20, 21))
  bins <- random_probe_bins(121)
  count <- function(w) count_fragment_midpoints(bam, bins, tlen_windows = w)
  expect_error(count(list(c(0, 1000))), "unique, non-empty names")
  expect_error(count(list(a = c(0, 1000), a = c(0, 150))), "unique, non-empty names")
  expect_error(count(list(a = c(300, 0))), "the lower first: a")
  expect_error(count(list(a = c(0, Inf))), "the lower first: a")
  expect_identical(names(count(list(a = c(0, 1000)))), "a")
})

test_that("forest node and feature indices must be whole numbers, and features numeric", {
  tr <- list(left = c(2, 0, 0), right = c(3, 0, 0), split_var = c(1, 0, 0), split_point = c(1, NA, NA), prediction = c(NA, 10, 20))
  ok <- list(type = "regression", trees = list(tr))
  expect_true(JumbleCNV:::validate_forest_payload(ok, 1))
  frac <- ok; frac$trees[[1]]$left[1] <- 2.5
  expect_error(JumbleCNV:::validate_forest_payload(frac, 1), "left must hold whole numbers")
  frac_var <- ok; frac_var$trees[[1]]$split_var[1] <- 1.4
  expect_error(JumbleCNV:::validate_forest_payload(frac_var, 1), "split_var must hold whole numbers")
  m <- new_jumble_model("hrd", "forest", "z_var_loss", list(type = "regression", trees = list(tr)))
  expect_error(predict_jumble_model(m, data.frame(z_var_loss = factor(c("3", "0.5")))), "not numeric: z_var_loss")
  expect_equal(predict_jumble_model(m, data.frame(z_var_loss = c(3, 0.5))), c(20, 10))
})

test_that("the JumbleHRD score needs a one-row table and fractions in (0, 1]", {
  v <- data.table::data.table(var_gain = 120, var_loss = 90, var_focal_gain = 20, var_focal_loss = 15)
  expect_error(compute_jumble_hrd(rbind(v, v), fractions = 0.5), "one row; it has 2")
  expect_error(compute_jumble_hrd(v, fractions = 1.2), "in \\(0, 1\\]")
  expect_error(compute_jumble_hrd(v, fractions = numeric(0)), "at least one number")
  expect_error(compute_jumble_hrd(v, fractions = 0), "in \\(0, 1\\]")
  expect_true("calibrated" %in% names(compute_jumble_hrd(v, fractions = c(0.3, 1))))
})
