# An arm with fewer than this many 5 Mb bins is not measured (see compute_cn_variability()).
HRD_MIN_BINS_PER_ARM <- 3

#' Within-Arm Copy-Number Variability
#'
#' Continuous, length-weighted measures of copy-number change within chromosome arms, computed on the same 5 Mb bins as
#' \code{\link{cn_feature_bins}} (target log2 reduced to segment values on 1 Mb, then medians on 5 Mb bins from
#' the arm definitions, centromeric bins dropped), so a region with many targets weighs no more than its genomic
#' length. For bin \eqn{i} on arm \eqn{a} with value \eqn{x_i} and length \eqn{w_i} (Mb), \eqn{d_i = x_i -
#' \mathrm{median}_a(x)} is the deviation from the arm's own level and \eqn{f_i = x_i - t_i} the deviation from the
#' trend \eqn{t_i}, a running median over five bins (25 Mb) within the chromosome:
#' \itemize{
#'   \item \code{var_gain} = \eqn{\sum_i w_i \max(0, d_i)}, within-arm gain;
#'   \item \code{var_loss} = \eqn{\sum_i w_i \max(0, -d_i)}, within-arm loss;
#'   \item \code{var_focal_gain} = \eqn{\sum_i w_i \max(0, \min(d_i, f_i))}, gain above both the arm level and the trend;
#'   \item \code{var_focal_loss} = \eqn{\sum_i w_i \max(0, \min(-d_i, -f_i))}, loss below both.
#' }
#' A whole-arm change is absorbed by the arm's level. The
#' areas scale with the tumour DNA fraction. Chromosomes 1 to 22 and X. An arm with fewer
#' than three bins is not measured (its bins enter no sum, after the arm medians and the trend are computed on the
#' full chromosome): a one-bin arm has no within-arm deviation, and a two-bin arm's is a difference of two values
#' that the arm median halves, not a measurement of variability. On the package's bins these are the acrocentric short
#' arms and 18p. When no arm is measured, the four areas are \code{NA} and a warning says so; a flat profile has
#' areas of zero.
#'
#' @param targets Targets data.table with \code{chromosome}, \code{start}, \code{end}, \code{log2} and \code{segment}.
#' @param genome Genome build for the arm definitions (\code{"hg19"} or \code{"hg38"}).
#' @return A one-row data.table: \code{var_gain}, \code{var_loss}, \code{var_focal_gain}, \code{var_focal_loss}
#'   (Mb times log2 ratio; \code{NA} when no arm is measured), \code{n_bins} (the bins measured, on arms of at least three), \code{n_arms} (the arms
#'   measured), \code{arms_measurable} (the arms of chromosomes 1 to 22 and X with at least three bins in the build,
#'   whatever the assay: 40 on hg19 and hg38), \code{bin_mb} (5) and \code{trend_mb} (25).
#' @noRd
compute_cn_variability <- function(targets, genome = "hg19") {
  bins <- cn_feature_bins(targets, snps = NULL, genome = genome)
  bins <- bins[chromosome %in% c(1:22, "X")]
  bins <- bins[, if (.N >= HRD_MIN_BINS_PER_ARM) .SD, by = arm]
  w <- (bins$end - bins$start) / 1e6
  d <- bins$log2 - bins$arm_median
  f <- bins$log2 - bins$long_median
  measured <- nrow(bins) > 0                     # no arm measured: the areas are missing, not zero
  if (!measured) {
    warning("No chromosome arm has ", HRD_MIN_BINS_PER_ARM, " or more measured 5 Mb bins; the variability areas ",
            "and the JumbleHRD score are not computed (NA).", call. = FALSE)
  }
  area <- function(x) if (measured) sum(w * x) else NA_real_
  data.table(
    var_gain = area(pmax(0, d)),
    var_loss = area(pmax(0, -d)),
    var_focal_gain = area(pmax(0, pmin(d, f))),
    var_focal_loss = area(pmax(0, pmin(-d, -f))),
    n_bins = nrow(bins),
    n_arms = data.table::uniqueN(bins$arm),
    arms_measurable = length(measurable_arms(genome)),
    bin_mb = 5,
    trend_mb = 25
  )
}

#' The arms the variability can measure on a genome build
#'
#' The arms of chromosomes 1 to 22 and X that the 5 Mb binning of \code{\link{cn_feature_bins}} gives at least
#' \code{HRD_MIN_BINS_PER_ARM} bins (the centromeric bin dropped), independent of any sample: what \code{n_arms}
#' is read against. An assay measures fewer when its bins leave an arm empty.
#' @param genome \code{"hg19"} or \code{"hg38"}.
#' @return A character vector of arm names.
#' @noRd
measurable_arms <- function(genome = "hg19") {
  arms <- data.table::as.data.table(get_chrom_arms(genome))[chromosome %in% c(1:22, "X")]
  n <- vapply(seq_len(nrow(arms)), function(i) {
    starts <- seq(arms$start[i], arms$end[i] - 5e6, 5e6)
    length(starts) - 1L                                   # the centromeric bin is dropped
  }, integer(1))
  arms$arm[n >= HRD_MIN_BINS_PER_ARM]
}
