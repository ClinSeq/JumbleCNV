library(testthat)
library(JumbleCNV)

# Circular binary segmentation written from the published method (R/cbs.R, src/cbs.c). The acceptance is
# behavioural: identical outlier smoothing and breakpoints within one bin of DNAcopy's on simulated profiles when
# DNAcopy is installed (black-box), plus exact checks of the statistic against a naive
# implementation and of the calibrated tail approximation against simulation.

naive_tmax <- function(x, min_width = 2) {
  m <- length(x); best <- 0; arg <- c(NA, NA)
  for (i in 0:(m - 1)) for (j in (i + 1):m) {
    k <- j - i
    if (k < min_width || m - k < min_width) next
    a <- x[(i + 1):j]; b <- x[-((i + 1):j)]
    s2 <- (sum((a - mean(a))^2) + sum((b - mean(b))^2)) / (m - 2)
    t <- abs(mean(a) - mean(b)) / sqrt(s2 * (1 / k + 1 / (m - k)))
    if (t > best) { best <- t; arg <- c(i, j) }
  }
  list(t = best, i = arg[1], j = arg[2])
}

# R reference of the permutation kernel: the same Fisher-Yates shuffle on the key's uniform stream (C_cbs_unif), the
# maximal arc value over the hybrid's short arcs (or all arcs) that the span rule admits, an exceedance when it
# reaches v_obs within 1e-12
ref_perm <- function(x, nperm, min_width, kmax, v_obs, r, bdry, key, pos = NULL, min_span = 0) {
  m <- length(x); y <- x; kend <- m - min_width
  u <- .Call(JumbleCNV:::C_cbs_unif, key, as.integer(nperm * (m - 1))); ui <- 0
  all_short <- 2 * kmax + 1 >= m - 1 || kmax >= kend
  ks <- if (all_short) min_width:kend else c(min_width:min(kmax, kend), max(m - kmax, min_width):kend)
  # per arc length k, the arcs x[(j-k+1):j] that the span rule admits: the arc, the markers before it and the markers
  # after it each span at least min_span (an empty piece is admitted)
  adm <- lapply(seq_len(m), function(k) {
    j <- k:m; i <- j - k
    if (is.null(pos)) return(rep(TRUE, length(j)))
    pos[j] - pos[i + 1] >= min_span & (i == 0 | pos[pmax(i, 1)] - pos[1] >= min_span) &
      (j == m | pos[m] - pos[pmin(j + 1, m)] >= min_span)
  })
  exceed <- 0; done <- 0; outcome <- -1; next_b <- 1
  for (p in seq_len(nperm)) {
    for (i in (m - 1):1) { ui <- ui + 1; j <- floor(u[ui] * (i + 1)); t <- y[i + 1]; y[i + 1] <- y[j + 1]; y[j + 1] <- t }
    S <- c(0, cumsum(y)); mu <- S[m + 1] / m
    v <- max(vapply(ks, function(k) {
      j <- (k:m)[adm[[k]]]
      if (length(j)) max((S[j + 1] - S[j - k + 1] - k * mu)^2) / (k * (m - k)) else -1
    }, 0))
    if (v >= v_obs * (1 - 1e-12)) exceed <- exceed + 1
    done <- p
    if (exceed >= r) { outcome <- 0; break }
    if (length(bdry)) {
      while (next_b <= length(bdry) && bdry[next_b] < p) next_b <- next_b + 1
      if (next_b <= length(bdry) && bdry[next_b] == p && exceed < next_b) { outcome <- 1; break }
    }
  }
  c(exceed, done, outcome)
}

test_that("the C statistic equals the naive maximal t statistic over all arcs", {
  set.seed(3)
  for (rep in 1:8) {
    m <- sample(8:40, 1)
    x <- rnorm(m) + rep(c(0, 2, 0), c(m %/% 3, m %/% 4, m - m %/% 3 - m %/% 4))
    s <- .Call(JumbleCNV:::C_cbs_stat, x, 2L, 25L, NULL, 0)
    nv <- naive_tmax(x)
    expect_equal(s[1], nv$t, tolerance = 1e-10)
    expect_equal(c(s[2], s[3]), c(nv$i, nv$j))
  }
})

test_that("permutations depend on their key only, not on R's random state, and stop early as documented", {
  set.seed(1); x <- c(rnorm(60), rnorm(20, 3), rnorm(60))
  s <- .Call(JumbleCNV:::C_cbs_stat, x, 2L, 25L, NULL, 0)
  key <- c(1, 0, 140)
  set.seed(5); s5 <- .Random.seed; a <- .Call(JumbleCNV:::C_cbs_perm, x, 10000L, 2L, 140L, s[7], 101L, integer(0), key, NULL, 0)
  expect_identical(.Random.seed, s5)                     # R's generator is not touched
  set.seed(99); b <- .Call(JumbleCNV:::C_cbs_perm, x, 10000L, 2L, 140L, s[7], 101L, integer(0), key, NULL, 0)
  expect_identical(a, b)
  expect_equal(a[1], 0)                                  # a 3-SD step is never beaten by a permutation
  bd <- JumbleCNV:::cbs_boundary(0.05, 10000, 101L)
  e <- .Call(JumbleCNV:::C_cbs_perm, x, 10000L, 2L, 140L, s[7], 101L, bd, key, NULL, 0)
  expect_equal(e[3], 1); expect_lt(e[2], 10000)          # declared early by the boundary
  null <- rnorm(140)
  s0 <- .Call(JumbleCNV:::C_cbs_stat, null, 2L, 25L, NULL, 0)
  n0 <- .Call(JumbleCNV:::C_cbs_perm, null, 10000L, 2L, 140L, s0[7], 101L, bd, key, NULL, 0)
  expect_equal(n0[3], 0); expect_lt(n0[2], 10000)        # null accepted early
  # the segmentation as a whole does not depend on R's random state
  y <- c(rnorm(300, sd = 0.3), rnorm(40, 0.35, 0.3), rnorm(300, sd = 0.3))
  set.seed(2); c1 <- JumbleCNV:::cbs_changepoints(y); set.seed(3); c2 <- JumbleCNV:::cbs_changepoints(y)
  expect_identical(c1, c2)
})

test_that("the permutation stream is uniform, reproducible per key and differs between keys", {
  u <- .Call(JumbleCNV:::C_cbs_unif, c(7, 0, 100), 200000L)
  expect_identical(u, .Call(JumbleCNV:::C_cbs_unif, c(7, 0, 100), 200000L))
  expect_true(all(u >= 0 & u < 1))
  expect_lt(abs(mean(u) - 0.5), 0.005); expect_lt(abs(stats::var(u) - 1 / 12), 0.002)
  expect_gt(stats::chisq.test(table(cut(u, seq(0, 1, by = 0.05))))$p.value, 1e-4)
  expect_lt(abs(stats::cor(u[-1], u[-length(u)])), 0.01)            # no lag-1 correlation
  for (k in list(c(8, 0, 100), c(7, 1, 100), c(7, 0, 101))) {
    expect_false(isTRUE(all.equal(u[1:100], .Call(JumbleCNV:::C_cbs_unif, k, 100L))))
  }
})

test_that("the sequential boundary is increasing and bounded by nperm", {
  bd <- JumbleCNV:::cbs_boundary(0.05, 10000, 101L)
  expect_length(bd, 101); expect_true(all(diff(bd) >= 0)); expect_true(all(bd >= 1 & bd <= 10000))
  expect_gt(bd[1], 100)                                  # a change is never declared on a handful of permutations
})

test_that("the sequential boundary found by bisection equals its definition", {
  brute <- function(eta, nperm, r) {                   # the smallest j with P(count < i after j | r) < eta / r
    js <- seq_len(nperm)
    vapply(seq_len(r), function(i) {
      hit <- which(stats::phyper(i - 1, r, nperm - r, js) < eta / r)
      if (length(hit) == 0) nperm else as.integer(js[hit[1]])
    }, integer(1))
  }
  for (r in c(1L, 2L, 3L, 10L, 51L, 101L)) expect_identical(JumbleCNV:::cbs_boundary(0.05, 10000, r), brute(0.05, 10000, r))
  for (r in 1:11) expect_identical(JumbleCNV:::cbs_boundary(0.05, 1000, r), brute(0.05, 1000, r))
})

test_that("the permutation kernel counts exceedances exactly as the maximal-arc definition", {
  set.seed(11)
  for (rep in 1:6) {
    m <- sample(c(20L, 30L, 45L), 1); x <- rnorm(m) + rep(c(0, 1.5, 0), c(m %/% 2, 4, m - m %/% 2 - 4))
    kmax <- if (rep %% 2) 5L else m
    s <- .Call(JumbleCNV:::C_cbs_stat, x, 2L, min(kmax, 25L), NULL, 0)
    for (v in c(s[7], s[7] / 3, s[7] * 4)) for (bd in list(integer(0), c(6L, 9L, 12L))) {
      key <- c(rep, 0, m)
      a <- .Call(JumbleCNV:::C_cbs_perm, x, 40L, 2L, kmax, v, 3L, bd, key, NULL, 0)
      b <- ref_perm(x, 40L, 2L, kmax, v, 3L, bd, key)
      expect_equal(a, b)
    }
  }
})

test_that("the long-arc tail approximation tracks the simulated tail", {
  set.seed(11)
  m <- 500L; k <- 25L
  t2 <- vapply(seq_len(3000), function(i) .Call(JumbleCNV:::C_cbs_stat, rnorm(m), 2L, k, NULL, 0)[5], numeric(1))
  for (b in c(3.8, 4.2)) {
    emp <- mean(t2 > b)
    expect_lt(abs(log(JumbleCNV:::cbs_tail_long(b, m, k) / emp)), log(1.6), label = paste("b =", b))
  }
})

test_that("cbs_changepoints finds planted changes and nothing on a flat profile", {
  set.seed(12)
  x <- c(rnorm(300, sd = 0.2), rnorm(5, 1.5, 0.2), rnorm(200, sd = 0.2), rnorm(150, -0.5, 0.2))
  cp <- JumbleCNV:::cbs_changepoints(x)
  expect_identical(cp, c(300L, 305L, 505L))
  set.seed(13); expect_length(JumbleCNV:::cbs_changepoints(rnorm(1500, sd = 0.3)), 0)
})

test_that("when the strongest arc leaves one bin at each end, the arc is searched and the end bins are not cut off", {
  for (s in c(2, 5, 6)) {
    set.seed(s)
    x <- rnorm(1000, sd = 0.2); x[500:519] <- x[500:519] + 0.3; x[1] <- x[1000] <- 1.1
    y <- JumbleCNV:::cbs_smooth(x)
    expect_identical(c(y[1], y[1000]), c(1.1, 1.1))      # the end bins survive smoothing
    cp <- JumbleCNV:::cbs_changepoints(y)
    expect_length(cp, 2)
    expect_true(abs(cp[1] - 499) <= 1 && abs(cp[2] - 519) <= 1, info = paste(cp, collapse = ","))
  }
})

test_that("outlier smoothing equals DNAcopy's smooth.CNA when DNAcopy is installed", {
  skip_if_not_installed("DNAcopy")
  set.seed(7)
  for (rep in 1:8) {
    m <- sample(c(120, 600, 2000), 1)
    x <- rnorm(m, sd = runif(1, 0.1, 0.4)) + rep_len(rep(c(0, 0.6, -0.4, 0), round(m * c(0.375, 0.125, 0.25, 0.25))), m)
    idx <- sample(m, 10); x[idx] <- x[idx] + sample(c(-1, 1), 10, TRUE) * runif(10, 0.8, 4)
    ref <- DNAcopy::smooth.CNA(DNAcopy::CNA(x, rep(1, m), seq_len(m)))[[3]]
    expect_equal(JumbleCNV:::cbs_smooth(x), ref, tolerance = 1e-6)
  }
})

test_that("breakpoints agree with DNAcopy within one bin on simulated profiles when DNAcopy is installed", {
  skip_if_not_installed("DNAcopy")
  sim_profile <- function(m, seed) {
    set.seed(seed)
    n_seg <- sample(4:8, 1)
    lens <- as.vector(stats::rmultinom(1, m - n_seg * 5, rep(1, n_seg))) + 5
    means <- cumsum(sample(c(-0.8, -0.5, 0.4, 1.0), n_seg, TRUE)); means[seq(2, n_seg, by = 2)] <- 0
    rep(means, lens) + rnorm(m, sd = runif(1, 0.15, 0.35))
  }
  matched <- 0; total <- 0; mine_total <- 0; mine_matched <- 0
  for (seed in 1:10) {
    x <- sim_profile(c(400, 1000, 2000)[seed %% 3 + 1], seed)
    sm <- DNAcopy::smooth.CNA(DNAcopy::CNA(x, rep(1, length(x)), seq_along(x), data.type = "logratio"))
    set.seed(seed); out <- DNAcopy::segment(sm, alpha = 0.01, trim = 0.05, verbose = 0)$output$loc.end
    ref <- out[-length(out)]
    set.seed(seed); mine <- JumbleCNV:::cbs_changepoints(sm[[3]], alpha = 0.01)
    total <- total + length(ref); matched <- matched + sum(vapply(ref, function(p) any(abs(mine - p) <= 1), logical(1)))
    mine_total <- mine_total + length(mine); mine_matched <- mine_matched + sum(vapply(mine, function(p) any(abs(ref - p) <= 1), logical(1)))
  }
  expect_identical(matched, total)
  expect_identical(mine_matched, mine_total)
})

# Positions: the minimum span of a piece and the gap that forces a cut (used by the allelic pass; the log2 pass
# passes positions for the gap rule only)
test_that("with positions, no split leaves a piece shorter than min_span, and the statistic says so", {
  set.seed(21)
  x <- c(rnorm(30, sd = 0.2), rnorm(6, 2, 0.2), rnorm(30, sd = 0.2))
  pos <- seq(0, by = 1e6, length.out = 66)                 # markers 1 Mb apart: the planted piece spans 5 Mb
  expect_identical(JumbleCNV:::cbs_changepoints(x), c(30L, 36L))
  expect_identical(JumbleCNV:::cbs_changepoints(x, pos = pos, min_span = 5e6), c(30L, 36L))
  # at 6 Mb the 6-marker piece is too short, and the strongest admissible split is not accepted or lies elsewhere
  cuts <- JumbleCNV:::cbs_changepoints(x, pos = pos, min_span = 6e6)
  b <- c(0L, cuts, length(x)); for (q in seq_len(length(b) - 1)) expect_gte(pos[b[q + 1]] - pos[b[q] + 1], 6e6)
  expect_false(identical(cuts, c(30L, 36L)))
  # the C statistic reports no admissible split when every arc would leave a short piece
  s <- .Call(JumbleCNV:::C_cbs_stat, x[1:10], 2L, 25L, pos[1:10], 20e6)
  expect_true(is.na(s[1]))
  # without positions the arguments are inert
  expect_identical(.Call(JumbleCNV:::C_cbs_stat, x, 2L, 25L, NULL, 0), .Call(JumbleCNV:::C_cbs_stat, x, 2L, 25L, NULL, 1e9))
})

test_that("the permutation kernel enumerates the same admissible arcs as the statistic", {
  # with a span rule the permutations shuffle the values over the fixed positions and count an exceedance only through
  # an arc the rule admits (the arc, and the markers before and after it): the counts equal the R reference's on the
  # same shuffles, and differ from the counts over all arcs
  set.seed(22)
  x <- c(rnorm(20, sd = 0.3), rnorm(3, 1.5, 0.3), rnorm(20, sd = 0.3))
  pos <- c(seq(0, by = 1e6, length.out = 20), 20.2e6, 20.4e6, 20.6e6, seq(21e6, by = 1e6, length.out = 20))
  s <- .Call(JumbleCNV:::C_cbs_stat, x, 2L, 43L, pos, 2e6)
  expect_false(s[2] == 20 && s[3] == 23)                   # the 0.4 Mb piece cannot be an arc of its own
  differs <- FALSE
  for (kmax in c(5L, 43L)) for (v in s[7] * c(0.25, 0.5, 1)) {
    a <- .Call(JumbleCNV:::C_cbs_perm, x, 100L, 2L, kmax, v, 101L, integer(0), c(1, 0, 43), pos, 2e6)
    expect_equal(a, ref_perm(x, 100L, 2L, kmax, v, 101L, integer(0), c(1, 0, 43), pos, 2e6))
    differs <- differs || a[1] != ref_perm(x, 100L, 2L, kmax, v, 101L, integer(0), c(1, 0, 43))[1]
  }
  expect_true(differs)
})

test_that("a gap of max_gap or more cuts the series before anything is tested", {
  set.seed(23)
  x <- rnorm(40, sd = 0.2)                                 # flat: nothing to find
  pos <- c(seq(0, by = 1e6, length.out = 20), seq(30e6, by = 1e6, length.out = 20))   # 11 Mb gap after marker 20
  expect_identical(JumbleCNV:::cbs_changepoints(x), integer(0))
  expect_identical(JumbleCNV:::cbs_changepoints(x, pos = pos, max_gap = 5e6), 20L)
  expect_identical(JumbleCNV:::cbs_changepoints(x, pos = pos, max_gap = 11e6), 20L)   # at least
  expect_identical(JumbleCNV:::cbs_changepoints(x, pos = pos, max_gap = 12e6), integer(0))
  # a cut is forced even when the series is too short to test
  expect_identical(JumbleCNV:::cbs_changepoints(x[19:22], pos = pos[19:22], max_gap = 5e6), 2L)
  # pieces are segmented on their own: a change inside a piece is still found
  y <- c(rnorm(20, sd = 0.2), rnorm(10, sd = 0.2), rnorm(10, 2, 0.2))
  expect_identical(JumbleCNV:::cbs_changepoints(y, pos = pos, max_gap = 5e6), c(20L, 30L))
})

test_that("each piece between forced gaps is smoothed on its own: values across a gap change nothing in it", {
  set.seed(32)
  a <- c(rnorm(29, 0, 0.1), 1.0)[c(1:24, 30, 25:29)]           # one bin sticking out on side A, 5 bins from the gap
  pos <- c(seq_len(30) * 5e4, 9e6 + seq_len(30) * 5e4)          # a 7.55 Mb gap between the two sides
  quiet_b <- rnorm(30, 0, 0.1); noisy_b <- rnorm(30, 0, 1.5)
  sa <- function(b, p = pos) JumbleCNV:::cbs_smooth_pieces(c(a, b), p, 5e6)[1:30]
  expect_identical(sa(quiet_b), sa(noisy_b))
  pos_at_limit <- c(seq_len(30) * 5e4, 1.5e6 + 5e6 + (seq_len(30) - 1) * 5e4)   # a gap of exactly the limit splits too
  expect_identical(sa(quiet_b, pos_at_limit), sa(noisy_b, pos_at_limit))
  expect_false(identical(sa(quiet_b), a))                        # the outlier on side A is smoothed
  expect_false(identical(JumbleCNV:::cbs_smooth(c(a, noisy_b))[1:30], sa(noisy_b)))   # whole-series smoothing differs
  cuts_a <- function(b) {
    tg <- data.table::data.table(chromosome = "1", start = pos, end = pos + 199, log2 = c(a + rep(c(0, 1), each = 15), b))
    ct <- JumbleCNV:::cbs_cuts(tg, alpha = 0.01, nperm = 1000)$chrom[["1"]]
    list(y = ct$y[1:30], cuts = ct$cuts[cut < 30])
  }
  expect_identical(cuts_a(quiet_b), cuts_a(noisy_b))
})
