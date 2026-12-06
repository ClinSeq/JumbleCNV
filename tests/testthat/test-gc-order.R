library(testthat)
library(JumbleCNV)

# GC is never corrected after the reference (docs/METHODS.md 4.5): the query's log ratio, centred on its own backbone
# median, is fitted in one robust fit on a constant, the reference median, a GC spline and the reference components;
# nothing reference-derived is subtracted before that fit and no GC step follows it. On the simulated engine_synthetic
# fixtures, a strong non-linear GC curve and 2^(m/2), m the bin's reference median, multiplied into a tumor's counts
# leave its profile unchanged, which they do not when the reference median is subtracted before the fit or GC is
# fitted before the other columns, and a large planted loss is not read as GC bias.

engine_dir <- function() {
  td <- system.file("testdata", "engine_synthetic", package = "JumbleCNV")
  if (td == "") td <- "inst/testdata/engine_synthetic"
  skip_if(!file.exists(file.path(td, "reference.RDS")), "engine_synthetic fixtures not found")
  td
}

test_that("the joint basis is the constant, the reference median, the GC spline and the reference components", {
  ns <- asNamespace("JumbleCNV")
  X <- get("joint_basis", ns)(data.table::data.table(gc = seq(0.3, 0.6, length.out = 100), refmedian = rnorm(100),
                                                     PC1 = rnorm(100), PC2 = rnorm(100)))
  expect_identical(colnames(X), c("intercept", "refmedian", "gc1", "gc2", "gc3", "gc4", "PC1", "PC2"))
})

test_that("a collinear basis (a small reference) is fitted on its independent columns instead of failing", {
  set.seed(9)
  n <- 500
  x <- rnorm(n)
  X <- cbind(intercept = 1, refmedian = x, PC1 = 2 * x, PC2 = rnorm(n))   # PC1 duplicates the median column
  y <- 0.5 * x + rnorm(n, sd = 0.05)
  f <- JumbleCNV:::fit_l1_tv(y, X)
  expect_true(all(is.finite(f)))
  expect_lt(stats::median(abs(y - f)), 0.06)
  g <- JumbleCNV:::fit_robust_joint(y, X)
  expect_true(all(is.finite(g)))
  expect_lt(stats::median(abs(y - g)), 0.06)
})

test_that("the exact L1 + TV fit reaches an objective at or below its least-squares start and recovers planted coefficients", {
  set.seed(4)
  n <- 2000
  X <- cbind(1, rnorm(n), rnorm(n))
  y <- as.numeric(X %*% c(0.1, 1, -0.5)) + rt(n, df = 2) * 0.05
  y[800:1000] <- y[800:1000] - 1   # a planted loss: the robust fit must not chase it
  f <- JumbleCNV:::fit_l1_tv(y, X)
  obj <- function(fit) sum(abs(y - fit)) + sum(abs(diff(y - fit)))
  ls <- as.numeric(X %*% qr.solve(X, y))
  expect_lte(obj(f), obj(ls))
  cf <- qr.solve(X, f)
  expect_equal(unname(cf), c(0.1, 1, -0.5), tolerance = 0.05)
})

test_that("a strong GC curve times 2^(m/2), m the reference median, leaves the profile unchanged and a large loss is not absorbed as GC bias", {
  td <- engine_dir()
  ref_file <- file.path(td, "reference.RDS")
  gc <- readRDS(ref_file)$target_template$gc
  cnt <- readRDS(file.path(td, "samples", "engine_t3.counts.RDS"))
  scale_counts <- function(c0, mult) {
    for (k in c("count", "count_short", "count_medium")) c0[[k]] <- as.integer(round(c0[[k]] * mult))
    c0
  }
  run_counts <- function(c0) {
    f <- tempfile(fileext = ".counts.RDS"); saveRDS(c0, f)
    out <- tempfile(); dir.create(out)
    suppressMessages(suppressWarnings(run_jumble(f, ref_file, output_dir = out, annotation_mode = "none")))
    data.table::fread(list.files(out, pattern = "\\.jumble\\.csv$", full.names = TRUE))[is_target == TRUE]
  }
  g <- gc - 0.42
  # the curve also carries 2^(m/2), m each bin's reference median from compute_reference_pca()
  meta <- JumbleCNV:::compute_reference_pca(readRDS(ref_file))$bins_meta
  refmedian <- meta$refmedian[match(readRDS(ref_file)$target_template$bin, meta$bin)]
  curve <- exp(1.5 * g - 12 * g^2) * 2^(0.5 * refmedian); curve[!is.finite(curve)] <- 1
  # a single-copy loss in every cell over 400 contiguous target bins of chromosome 2
  tt <- data.table::as.data.table(readRDS(ref_file)$target_template)
  block <- which(tt$is_target & tt$chromosome == "2")[1:400]
  loss <- rep(1, length(gc)); loss[block] <- 0.5

  plain <- run_counts(cnt)
  curved <- run_counts(scale_counts(cnt, curve))
  lost <- run_counts(scale_counts(cnt, curve * loss))

  m <- Reduce(function(a, b) merge(a, b, by = "bin"),
              list(plain[, .(bin, a = log2)], curved[, .(bin, b = log2)], lost[, .(bin, c = log2)]))
  expect_lt(stats::quantile(abs(m$b - m$a), 0.99, na.rm = TRUE), 0.05)
  in_block <- m$bin %in% tt$bin[block]
  expect_lt(abs(stats::median((m$c - m$b)[in_block], na.rm = TRUE) + 1), 0.15)
  expect_lt(abs(stats::median((m$c - m$b)[!in_block], na.rm = TRUE)), 0.05)
})

test_that("a large lost gene at the low-GC end is not fitted away: the backbone weights cap each gene at 25 bins", {
  # Without the weights the 400 deleted bins dominate the low-GC end and the GC term follows them (with unit weights
  # a -0.6 loss reads about -0.43 by L1 + TV and -0.15 by Huber regression on this profile)
  set.seed(1)
  n <- 3000; gc <- stats::runif(n, 0.36, 0.65); blk <- 1201:1600; gc[blk] <- stats::runif(400, 0.30, 0.36)
  sparse <- sample(setdiff(seq_len(n), blk), 60); gc[sparse] <- stats::runif(60, 0.30, 0.36)
  y <- 4 * (gc - 0.47)^2 + stats::rnorm(n, sd = 0.05); y[blk] <- y[blk] - 0.6
  d <- data.table::data.table(chromosome = "1", gc = gc, refmedian = 0, gene = ifelse(seq_len(n) %in% blk, "BIG", ""))
  X <- JumbleCNV:::joint_basis(d); w <- JumbleCNV:::compute_backbone_weights(d)
  expect_equal(unique(w[blk]), 25 / 400)
  lev <- function(f) { r <- y - f; stats::median(r[blk]) - stats::median(r[-blk]) }
  expect_lt(abs(lev(JumbleCNV:::fit_l1_tv(y, X, w)) + 0.6), 0.03)
  expect_lt(abs(lev(JumbleCNV:::fit_robust_joint(y, X, NULL, w)) + 0.6), 0.05)
  expect_gt(lev(JumbleCNV:::fit_l1_tv(y, X)), -0.5)                    # the unweighted fit lifts it
  # unit weights are the unweighted fit exactly; weight 0 (chrX, chrY) is corrected but not fitted
  expect_identical(JumbleCNV:::fit_l1_tv(y, X), JumbleCNV:::fit_l1_tv(y, X, rep(1, n)))
  w0 <- rep(1, n); w0[2901:3000] <- 0; y2 <- y; y2[2901:3000] <- y2[2901:3000] + 5
  expect_equal(JumbleCNV:::fit_l1_tv(y2, X, w0)[1:2900], JumbleCNV:::fit_l1_tv(y[1:2900], X[1:2900, ])[1:2900], tolerance = 1e-6)
  expect_true(all(is.finite(JumbleCNV:::fit_l1_tv(y2, X, w0)[2901:3000])))
})
