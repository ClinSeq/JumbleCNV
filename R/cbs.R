#' Circular Binary Segmentation
#'
#' Segmentation of a vector of log ratios into regions of equal mean by circular binary segmentation (CBS), written
#' from the published method (Olshen, Venkatraman, Lucito and Wigler 2004, Biostatistics 5:557; Venkatraman and
#' Olshen 2007, Bioinformatics 23:657) with the hybrid p-value and the sequential stopping rule of the 2007 paper.
#' The segment is viewed as a circle; for every pair of positions `i < j` the arc `x[(i+1):j]` is compared with the
#' rest by a two-sample t statistic, and the maximal absolute statistic `T` over all arcs is the test statistic. A
#' change is declared when the p-value of `T` under permutation of the segment is below `alpha`, and the segment is
#' split at `i` and `j` (two or three pieces); the procedure recurses until no segment splits. A piece of fewer than
#' `min_width` markers left before or after the arc joins it; when both are that short, no cut is made and the arc, without
#' the two end pieces, is segmented on its own; the end pieces stay with the segments beside them.
#'
#' For a segment of fewer than `nmin` markers the p-value is the full permutation p-value. Otherwise it is the hybrid
#' bound `P(T1 > b) + P(T2 > b)`, where `T1` is the maximum over arcs whose minor arc has at most `kmax` markers
#' (permutation) and `T2` the maximum over the other arcs, whose tail probability is approximated by the formula of
#' Siegmund (1988) and Yao (1989) for the maximum of a Gaussian random field (see [cbs_tail_long()]). Permutations
#' stop early: as soon as the permuted statistic has exceeded the observed one `r` times (the null is accepted), or
#' when the sequential boundary of [cbs_boundary()] is crossed (a change is declared).
#'
#' @param x Numeric vector of values in genomic order (one chromosome, no NA).
#' @param alpha Significance level to accept a change.
#' @param nperm Number of permutations.
#' @param min_width Minimum number of markers in a changed segment; a piece of fewer markers left before or after a
#'   significant arc joins the arc, unless the piece on the other side is that short too.
#' @param kmax Largest minor-arc length handled by permutation in the hybrid method.
#' @param nmin Smallest segment length for which the hybrid method is used.
#' @param eta Type I error of the sequential boundary.
#' @param boundary Sequential boundary from [cbs_boundary()], computed from `alpha`, `nperm` and `eta` when `NULL`.
#' @param seed Whole number keying the permutation streams (with each segment's offset and length); the result does
#'   not depend on R's random-number state.
#' @param pos Optional genomic position of each marker, non-decreasing; needed for `min_span` and `max_gap`.
#' @param min_span With `pos`: a split is admitted only when every piece it leaves (the arc, and the markers before
#'   and after it) extends over at least this distance, from its first marker to its last. Permutations shuffle the
#'   values over the fixed positions, so the reference distribution is formed over the same admissible splits.
#' @param max_gap With `pos`: two consecutive markers at least this far apart are never in one segment; the series is
#'   cut there before anything is tested, and each piece is segmented on its own.
#' @return Integer vector of the 0-based change positions (a change after `x[p]`), sorted; empty when the vector is
#'   one segment.
#' @useDynLib JumbleCNV, .registration = TRUE
#' @noRd
cbs_changepoints <- function(x, alpha = 0.01, nperm = 10000, min_width = 2, kmax = 25, nmin = 200, eta = 0.05,
                             boundary = NULL, seed = 1, pos = NULL, min_span = 0, max_gap = Inf) {
  m <- length(x)
  if (!is.null(pos)) {
    pos <- as.numeric(pos)
    if (length(pos) != m) stop("pos must have one position per marker")
    if (is.unsorted(pos)) stop("pos must be non-decreasing")
  }
  # cuts forced by the gap rule, each piece then segmented on its own
  changes <- if (!is.null(pos) && is.finite(max_gap)) which(diff(pos) >= max_gap) else integer(0)
  if (m < 2 * min_width) return(changes)
  r_full <- floor(alpha * nperm) + 1L                      # exceedances at which the null is accepted
  if (is.null(boundary)) boundary <- cbs_boundary(eta, nperm, r_full)
  bounds <- c(0L, changes, m)
  stack <- lapply(seq_len(length(bounds) - 1), function(q) c(bounds[q], bounds[q + 1] - bounds[q]))   # (offset, length)
  while (length(stack) > 0) {
    seg <- stack[[length(stack)]]; stack[[length(stack)]] <- NULL
    off <- seg[1]; n <- seg[2]
    if (n < 2 * min_width) next
    y <- x[(off + 1):(off + n)]
    p_seg <- if (is.null(pos)) NULL else pos[(off + 1):(off + n)]
    if (!is.null(p_seg) && p_seg[n] - p_seg[1] < 2 * min_span) next   # no split can leave two pieces of the span
    s <- .Call(C_cbs_stat, y, as.integer(min_width), as.integer(kmax), p_seg, as.numeric(min_span))
    if (is.na(s[1])) next
    if (n < nmin) {                                        # full permutation p-value over all arcs
      res <- .Call(C_cbs_perm, y, as.integer(nperm), as.integer(min_width), as.integer(n), s[7],
                   r_full, boundary, as.numeric(c(seed, off, n)), p_seg, as.numeric(min_span))
      change <- res[3] == 1 || (res[3] == -1 && res[1] / nperm < alpha)
    } else {                                               # hybrid
      k_use <- min(kmax, n %/% 2)
      p_long <- if (is.na(s[5])) 0 else cbs_tail_long(s[1], n, k_use)
      if (p_long >= alpha) {
        change <- FALSE
      } else {
        thresh <- alpha - p_long
        r_hyb <- floor(thresh * nperm) + 1L
        bdry <- if (r_hyb == r_full) boundary else cbs_boundary(eta, nperm, r_hyb)
        res <- .Call(C_cbs_perm, y, as.integer(nperm), as.integer(min_width), as.integer(k_use), s[7],
                     r_hyb, bdry, as.numeric(c(seed, off, n)), p_seg, as.numeric(min_span))
        change <- res[3] == 1 || (res[3] == -1 && res[1] / nperm + p_long < alpha)
      }
    }
    if (!change) next
    i <- as.integer(s[2]); j <- as.integer(s[3])
    if (i < min_width && n - j < min_width) {             # both end pieces too short: no cut, the arc is searched
      if (j - i >= 2 * min_width) stack[[length(stack) + 1]] <- c(off + i, j - i)
      next
    }
    if (i < min_width) i <- 0L                             # an end piece shorter than min_width joins the arc
    if (n - j < min_width) j <- n
    if (i > 0) changes <- c(changes, off + i)
    if (j < n) changes <- c(changes, off + j)
    pieces <- unique(c(0L, i, j, n))
    for (q in seq_len(length(pieces) - 1)) {
      len <- pieces[q + 1] - pieces[q]
      if (len >= 2 * min_width) stack[[length(stack) + 1]] <- c(off + pieces[q], len)
    }
  }
  sort(unique(changes))
}
#' Siegmund's Function nu
#' `nu(x) = 2 x^-2 exp(-2 sum_{l>=1} l^-1 Phi(-x sqrt(l) / 2))` (Siegmund 1988), the series truncated when the
#' terms vanish.
#' @noRd
cbs_nu <- function(x) {
  vapply(x, function(v) {
    if (v <= 0) return(1)
    l <- 1:200
    2 / v^2 * exp(-2 * sum(stats::pnorm(-v * sqrt(l) / 2) / l))
  }, numeric(1))
}
#' Tail Probability of the Long-Arc Maximum
#'
#' Approximation of `P(T2 > b)` for the maximum over arcs whose both parts exceed `k` markers in a segment of `m`
#' markers (Venkatraman and Olshen 2007, after Siegmund 1988 and Yao 1989): with `delta = k / m`,
#' `P(T2 > b) ~ C b^3 phi(b) int_delta^(1 - delta) nu(b sqrt(A / (m t (1 - t))))
#' / (t^2 (1 - t)^2) dt`, `nu` from [cbs_nu()]. `C`
#' (with `A = 1`) is calibrated by simulation on standard-normal data: the approximation is within about 20 % of the
#' empirical tail of `T2` where P > 0.004, for segments of 200 to 2000 markers and k = 25.
#' @noRd
cbs_tail_long <- function(b, m, k, C = CBS_TAIL_C, A = CBS_TAIL_A) {
  delta <- k / m
  if (delta >= 0.5 || !is.finite(b)) return(if (is.finite(b)) 0 else 0)
  f <- function(t) cbs_nu(b * sqrt(A / (m * t * (1 - t)))) / (t^2 * (1 - t)^2)
  int <- tryCatch(stats::integrate(f, delta, 1 - delta, subdivisions = 200L)$value, error = function(e) NA_real_)
  if (is.na(int)) return(1)
  p <- C * b^3 * stats::dnorm(b) * int
  min(1, max(0, p))
}
CBS_TAIL_C <- 0.187   # calibrated (see tests/testthat/test-cbs.R)
CBS_TAIL_A <- 1
#' Sequential Boundary for Early Stopping
#'
#' The boundary `b_1 < ... < b_r` of Venkatraman and Olshen (2007): permutations stop and a change is declared after
#' permutation `b_i` when fewer than `i` permuted statistics have exceeded the observed one. Conditioned on `r`
#' exceedances among all `nperm` permutations, the count after `j` permutations is hypergeometric; `b_i` is the
#' smallest `j` at which `P(count < i)` falls below `epsilon`, with `epsilon = eta / r` (Bonferroni) so that the
#' probability of stopping wrongly anywhere along the boundary is at most `eta`.
#' @noRd
cbs_boundary <- function(eta, nperm, r) {
  eps <- eta / r
  # P(count < i after j permutations | r in total) falls as j grows (more draws, stochastically more exceedances), so
  # the first j below eps is found by bisection; nperm when none is
  p_below <- function(i, j) stats::phyper(i - 1, r, nperm - r, j) < eps
  vapply(seq_len(r), function(i) {
    if (!p_below(i, nperm)) return(as.integer(nperm))
    lo <- 0L; hi <- as.integer(nperm)                     # p_below(i, hi) holds; p_below(i, lo) is taken as false
    while (hi - lo > 1L) {
      mid <- (lo + hi) %/% 2L
      if (p_below(i, mid)) hi <- mid else lo <- mid
    }
    hi
  }, integer(1))
}
#' Outlier Smoothing of Each Piece Between Forced Gaps
#'
#' [cbs_smooth()] applied to each run of markers that the gap rule keeps together (consecutive positions less than
#' `max_gap` apart), so that no value across a gap enters a piece's smoothing or its standard deviation.
#' @param x Values in genomic order.
#' @param pos Positions of the values, or `NULL` (one piece).
#' @param max_gap The gap rule (see [cbs_changepoints()]).
#' @return The smoothed values.
#' @noRd
cbs_smooth_pieces <- function(x, pos = NULL, max_gap = Inf) {
  if (is.null(pos) || !is.finite(max_gap) || length(x) < 2) return(cbs_smooth(x))
  piece <- cumsum(c(0, diff(as.numeric(pos)) >= max_gap))
  out <- x
  for (p in unique(piece)) {
    i <- which(piece == p)
    out[i] <- cbs_smooth(x[i])
  }
  out
}

#' Outlier Smoothing Before Segmentation
#'
#' The smoothing step published with CBS (Olshen et al. 2004; `smooth.CNA` in the DNAcopy documentation): a value
#' farther than `outlier_sd` standard deviations beyond every other value in its smoothing region (`region` markers
#' on each side; above the largest of them or below the smallest) is moved to the region's median plus or minus
#' `smooth_sd` standard deviations. The standard deviation is the trimmed estimate of [cbs_sd()].
#' @noRd
cbs_smooth <- function(x, region = 10, outlier_sd = 4, smooth_sd = 2, trim = 0.025) {
  m <- length(x)
  if (m < 3) return(x)
  sd <- cbs_sd(x, trim)
  if (!is.finite(sd) || sd == 0) return(x)
  out <- x
  for (i in seq_len(m)) {
    lo <- max(1, i - region); hi <- min(m, i + region)
    nb <- x[c(lo:hi)][-(i - lo + 1)]
    if (length(nb) == 0) next
    if (x[i] - max(nb) > outlier_sd * sd || min(nb) - x[i] > outlier_sd * sd) {   # sticks out beyond every neighbor
      med <- stats::median(x[lo:hi])
      out[i] <- med + sign(x[i] - med) * smooth_sd * sd
    }
  }
  out
}
#' Trimmed Standard Deviation from Successive Differences
#' The lowest `1 - 2 trim` share of the squared successive differences, averaged and halved (successive differences of
#' a constant-mean series have twice the variance), divided by the variance of a standard normal truncated at the
#' `trim` quantiles so the estimate is unbiased for normal noise.
#' @noRd
cbs_sd <- function(x, trim = 0.025) {
  d2 <- sort(diff(x)^2)
  d2 <- d2[is.finite(d2)]
  n_keep <- round((1 - 2 * trim) * length(d2))
  if (n_keep < 2) return(NA_real_)
  z <- stats::qnorm(1 - trim)
  inflation <- 1 - 2 * z * stats::dnorm(z) / (1 - 2 * trim)   # variance of a normal truncated at +-z
  sqrt(sum(d2[seq_len(n_keep)]) / (2 * n_keep) / inflation)
}
