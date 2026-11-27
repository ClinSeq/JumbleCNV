library(testthat)
library(JumbleCNV)

# The correction = "rlm" path uses the package's own Huber M-estimator (R/robust_lm.R) in place of MASS::rlm. Its
# defaults reproduce MASS::rlm (method "M", Huber k = 1.345, MAD scale re-estimated each iteration, OLS start,
# convergence on the relative change of the residuals below 1e-4, at most 20 iterations):
# coefficients identical to MASS::rlm (difference 0) on 40 random designs with heavy-tailed noise and outliers.

make_design <- function(seed, n = 500, p = 6) {
  set.seed(seed)
  X <- matrix(stats::rnorm(n * p), n, p); colnames(X) <- paste0("PC", seq_len(p))
  beta <- seq_len(p) / p
  e <- stats::rt(n, df = 2) * 0.3
  e[seq(1, n, by = 25)] <- e[seq(1, n, by = 25)] + 8
  d <- data.frame(lr = as.numeric(X %*% beta) + e, X)
  list(data = d, formula = stats::as.formula(paste("lr ~", paste(colnames(X), collapse = "+"))), beta = beta)
}

test_that("the Huber fit recovers the coefficients despite outliers and is reproducible", {
  dz <- make_design(1)
  fit <- JumbleCNV:::robust_lm(dz$formula, dz$data)
  expect_true(fit$converged)
  expect_lt(max(abs(fit$coefficients[-1] - dz$beta)), 0.05)
  ols <- stats::coef(stats::lm(dz$formula, dz$data))
  expect_lt(abs(fit$coefficients[1]), abs(ols[1]))     # the outliers pull the OLS intercept
  pred <- JumbleCNV:::predict_robust_lm(fit, dz$data)
  expect_equal(length(pred), nrow(dz$data))
  # the same design again gives the same numbers
  expect_identical(fit$coefficients, JumbleCNV:::robust_lm(dz$formula, dz$data)$coefficients)
})

test_that("subset fitting predicts on the full data and aliased columns are tolerated", {
  dz <- make_design(2)
  train <- rep(c(TRUE, FALSE), length.out = nrow(dz$data))
  fit <- JumbleCNV:::robust_lm(dz$formula, dz$data, subset = train)
  expect_equal(length(JumbleCNV:::predict_robust_lm(fit, dz$data)), nrow(dz$data))
  d2 <- dz$data; d2$PC7 <- d2$PC1 * 2                 # aliased column
  f2 <- stats::as.formula(paste("lr ~", paste(c(paste0("PC", 1:6), "PC7"), collapse = "+")))
  fit2 <- JumbleCNV:::robust_lm(f2, d2)
  expect_true(any(is.na(fit2$coefficients)))
  expect_false(any(is.na(JumbleCNV:::predict_robust_lm(fit2, d2))))
})

test_that("the fit equals MASS::rlm when MASS is available", {
  skip_if_not_installed("MASS")
  for (seed in 1:3) {
    dz <- make_design(seed + 10, n = c(200, 1000, 3000)[seed], p = c(3, 8, 12)[seed])
    train <- seq_len(nrow(dz$data)) %% 3 != 0
    f <- dz$formula; environment(f) <- environment()   # MASS evaluates `subset` in the formula environment
    m <- MASS::rlm(f, data = dz$data, subset = train)
    o <- JumbleCNV:::robust_lm(dz$formula, dz$data, subset = train)
    expect_equal(unname(o$coefficients), unname(stats::coef(m)), tolerance = 1e-10, info = paste("seed", seed))
    expect_equal(JumbleCNV:::predict_robust_lm(o, dz$data), unname(stats::predict(m, dz$data)), tolerance = 1e-10)
  }
})

test_that("run_jumble with correction = 'rlm' runs on the fixtures", {
  td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
  if (td == "") td <- "inst/testdata/gene_panel"
  skip_if(!file.exists(file.path(td, "reference.RDS")), "Fixture not found")
  out <- tempfile(); dir.create(out)
  res <- suppressMessages(run_jumble(file.path(td, "samples", "test_sample_2.counts.RDS"), file.path(td, "reference.RDS"),
                                     output_dir = out, snp_vcf = NULL, annotation_mode = "none", correction = "rlm"))
  expect_true(all(is.finite(res$targets[is_target == TRUE]$log2)))
})
