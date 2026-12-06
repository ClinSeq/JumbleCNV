library(testthat)
library(JumbleCNV)

# Which reference components the joint fit uses (R/normalize.R, select_reference_components): the leading ones that
# each carry at least 0.05% of the components' variance, at most 25. The fixture references are too small to
# exercise the rule, so these tests do.

basis_with <- function(n_pc, shares, n = 500L) {
  set.seed(7)
  X <- cbind(`(Intercept)` = rep(1, n), refmedian = rnorm(n))
  pcs <- vapply(seq_len(n_pc), function(k) rnorm(n, sd = sqrt(shares[k])), numeric(n))
  colnames(pcs) <- paste0("PC", seq_len(n_pc))
  cbind(X, pcs)
}
pc_names <- function(X) grep("^PC[0-9]+$", colnames(X), value = TRUE)

test_that("components below the variance floor are dropped", {
  # ten components, the last three far below 0.05% of the variance
  shares <- c(100, 50, 20, 10, 5, 2, 1, 1e-4, 1e-4, 1e-4)
  X <- basis_with(10, shares)
  kept <- pc_names(JumbleCNV:::select_reference_components(X))
  expect_true(length(kept) >= 6 && length(kept) <= 7)
  expect_identical(kept, paste0("PC", seq_along(kept)))      # a leading block, in order
  expect_false("PC10" %in% kept)
})

test_that("no more than 25 components are kept, however flat the spectrum", {
  X <- basis_with(60, rep(1, 60))                            # a flat spectrum: every share is equal
  kept <- pc_names(JumbleCNV:::select_reference_components(X))
  expect_identical(length(kept), 25L)
  expect_identical(kept, paste0("PC", 1:25))
})

test_that("a small reference is left untouched", {
  X <- basis_with(8, c(100, 50, 20, 10, 5, 4, 3, 2))
  expect_identical(pc_names(JumbleCNV:::select_reference_components(X)), paste0("PC", 1:8))
  # 25 components, all well above the floor: the ceiling does not bind either
  X25 <- basis_with(25, seq(100, 1, length.out = 25))
  expect_identical(length(pc_names(JumbleCNV:::select_reference_components(X25))), 25L)
})

test_that("the non-component columns are never dropped", {
  X <- basis_with(40, rep(1, 40))
  out <- JumbleCNV:::select_reference_components(X)
  expect_true(all(c("(Intercept)", "refmedian") %in% colnames(out)))
  expect_identical(colnames(out)[1:2], c("(Intercept)", "refmedian"))
})

test_that("a basis with no components, or one, is returned unchanged", {
  X0 <- cbind(`(Intercept)` = rep(1, 10), refmedian = rnorm(10))
  expect_identical(JumbleCNV:::select_reference_components(X0), X0)
  X1 <- cbind(X0, PC1 = rnorm(10))
  expect_identical(JumbleCNV:::select_reference_components(X1), X1)
})

test_that("both fit paths use the same selection", {
  set.seed(11)
  n <- 400L
  X <- basis_with(60, rep(1, 60), n = n)
  y <- 0.3 * X[, "refmedian"] + rnorm(n, sd = 0.05)
  Xcap <- JumbleCNV:::select_reference_components(X)
  # the L1+TV path: fitting the full basis equals fitting the selected one, because it selects internally
  expect_equal(JumbleCNV:::fit_l1_tv(y, X), JumbleCNV:::fit_l1_tv(y, Xcap), tolerance = 1e-10)
  # the robust path likewise
  expect_equal(JumbleCNV:::fit_robust_joint(y, X), JumbleCNV:::fit_robust_joint(y, Xcap), tolerance = 1e-10)
})

test_that("on a large reference the components below the variance floor are neither fitted nor counted", {
  set.seed(3)
  n <- 4000L
  X <- basis_with(130, c(seq(100, 5, length.out = 10), rep(0.02, 120)), n = n)
  y <- 0.3 * X[, "refmedian"] + rnorm(n, sd = 0.1)
  expect_identical(pc_names(JumbleCNV:::select_reference_components(X)), paste0("PC", 1:10))
  expect_identical(attr(JumbleCNV:::fit_l1_tv(y, X), "n_components"), 10L)
  expect_identical(attr(JumbleCNV:::fit_robust_joint(y, X), "n_components"), 10L)
  expect_identical(pc_names(JumbleCNV:::select_reference_components(X, min_share = 0, max_components = Inf)),
                   paste0("PC", 1:130))
})

test_that("a component that adds nothing to the columns before it is neither fitted nor counted", {
  X <- basis_with(2, c(10, 5), n = 300L)
  set.seed(8)
  y <- 0.3 * X[, "refmedian"] + 0.2 * X[, "PC1"] + rnorm(300, sd = 0.05)
  for (dep in list(X[, "PC1"] - 2 * X[, "PC2"], X[, "PC1"])) {
    Xdep <- cbind(X, PC3 = dep)
    expect_identical(attr(fit_l1_tv(y, Xdep), "n_components"), 2L)
    expect_identical(attr(fit_robust_joint(y, Xdep), "n_components"), 2L)
    expect_equal(as.numeric(fit_l1_tv(y, Xdep)), as.numeric(fit_l1_tv(y, X)), tolerance = 1e-10)
    expect_equal(as.numeric(fit_robust_joint(y, Xdep)), as.numeric(fit_robust_joint(y, X)), tolerance = 1e-10)
  }
})

test_that("the fit is made when the bins outnumber the independent columns, however many dependent ones there are", {
  set.seed(9)
  n <- 20L
  X <- cbind(`(Intercept)` = 1, refmedian = rnorm(n), PC1 = rnorm(n))
  Xwide <- cbind(X, vapply(2:26, function(k) X[, "PC1"], numeric(n)))
  colnames(Xwide)[-(1:3)] <- paste0("PC", 2:26)
  y <- 0.5 + 0.3 * X[, "refmedian"] + rnorm(n, sd = 0.01)
  expect_equal(as.numeric(fit_l1_tv(y, Xwide)), as.numeric(fit_l1_tv(y, X)), tolerance = 1e-10)
  expect_equal(as.numeric(fit_robust_joint(y, Xwide)), as.numeric(fit_robust_joint(y, X)), tolerance = 1e-10)
  expect_lt(max(abs(y - fit_l1_tv(y, Xwide))), 0.05)
})

test_that("components without variance are neither kept nor counted", {
  set.seed(10)
  n <- 200L
  X <- cbind(`(Intercept)` = 1, refmedian = rnorm(n))
  Xflat <- cbind(X, matrix(0, n, 40, dimnames = list(NULL, paste0("PC", 1:40))))
  y <- 0.3 * X[, "refmedian"] + rnorm(n, sd = 0.05)
  expect_length(pc_names(JumbleCNV:::select_reference_components(Xflat)), 0)
  expect_identical(attr(fit_l1_tv(y, Xflat), "n_components"), 0L)
  expect_identical(attr(fit_robust_joint(y, Xflat), "n_components"), 0L)
  expect_equal(as.numeric(fit_l1_tv(y, Xflat)), as.numeric(fit_l1_tv(y, X)), tolerance = 1e-10)
})
