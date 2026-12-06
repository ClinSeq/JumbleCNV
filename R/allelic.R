# The allelic pass of the segmentation (docs/METHODS.md 5.3): breakpoints from allelic imbalance alone, so that a
# copy-neutral loss of heterozygosity, invisible in the depth ratio, gets a segment of its own. Three ingredients:
# each heterozygous site is mirrored to its major read
# share; one sample-wide overdispersion says how much the ratios scatter beyond binomial read sampling; and what a
# balanced site looks like at a given depth is the mean of that folded noise. What is left after subtracting it is
# segmented with the package's own CBS, over the sites themselves, with no piece under ALLELIC_MIN_SPAN.

# No piece of an allelic split spans less than this (first to last heterozygous site), in base pairs
ALLELIC_MIN_SPAN <- 5e6
# Mean of |Z| for a standard normal Z: the lift mirroring gives a balanced site, in units of its read noise
FOLDED_NORMAL_MEAN <- sqrt(2 / pi)
# Fewer deviations from the segments than this and every site is measured about 1/2; fewer sites than this and the
# overdispersion is taken as 1 (binomial)
ALLELIC_MIN_SITES_FOR_PHI <- 50L
# Within a log2 segment of at least this many heterozygous sites the scatter is measured about the segment's own
# level: a segment whose median major share exceeds 1/2 by more than ALLELIC_IMBALANCED_SCATTERS times its own
# scatter is imbalanced and measured about that share, folded; any other about 1/2, unfolded; a segment above
# ALLELIC_IMBALANCED_TO is near-homozygous and says little about read noise
ALLELIC_SEGMENT_MIN_SITES <- 20L
ALLELIC_IMBALANCED_SCATTERS <- 2
ALLELIC_IMBALANCED_TO <- 0.95

#' Overdispersion of the allele ratios
#'
#' How much the allele ratios at heterozygous sites scatter beyond binomial read sampling:
#' each site's deviation from its segment's level, in units of the binomial standard deviation
#' at its depth, pooled over the segments; the squared `mad` of those deviations about zero is the factor `phi` by
#' which the variance exceeds binomial sampling. Within a segment of at least `ALLELIC_SEGMENT_MIN_SITES` sites the
#' level is the median major share (deviation of the major share) when that share exceeds 1/2 by more than
#' `ALLELIC_IMBALANCED_SCATTERS` times the share's own `mad`, otherwise 1/2 (deviation of the ratio itself, unfolded,
#' which a balanced segment's mirroring would bias); a segment whose median major share exceeds
#' `ALLELIC_IMBALANCED_TO` is left out. Without segments, or with fewer than `ALLELIC_MIN_SITES_FOR_PHI` deviations
#' from them, the deviations are those of every site about 1/2, which is right while under half the sites are
#' imbalanced; with fewer than `ALLELIC_MIN_SITES_FOR_PHI` sites `phi` is 1. The effective reads at a site are
#' `depth / phi`. At least 1.
#'
#' @param het data.table of heterozygous sites with `allele_ratio`, `DP`, `chromosome`, `start`.
#' @param segments Optional data.table of segments (`chromosome`, `start_pos`, `end_pos`) to measure within.
#' @return A number, 1 or more.
#' @noRd
allelic_overdispersion <- function(het, segments = NULL) {
  h <- data.table::as.data.table(het)[is.finite(allele_ratio) & is.finite(DP) & DP > 0]
  z <- numeric(0)
  if (!is.null(segments) && nrow(segments) > 0 && nrow(h) > 0) {
    sg <- data.table::as.data.table(segments)[, .(chromosome = as.character(chromosome), start_pos, end_pos)]
    sg[, seg_id := .I]
    h[, chromosome := as.character(chromosome)]
    h[, pos2 := start]
    h[sg, seg_id := i.seg_id, on = .(chromosome, start >= start_pos, pos2 <= end_pos)]
    h[, pos2 := NULL]
    h[, major := pmax(allele_ratio, 1 - allele_ratio)]
    z <- h[!is.na(seg_id), {
      if (.N < ALLELIC_SEGMENT_MIN_SITES) numeric(0) else {
        c0 <- stats::median(major); s0 <- stats::mad(major, center = c0)
        if (c0 > ALLELIC_IMBALANCED_TO) numeric(0)
        else if (c0 - 0.5 > ALLELIC_IMBALANCED_SCATTERS * s0) (major - c0) / sqrt(c0 * (1 - c0) / DP)
        else (allele_ratio - 0.5) / sqrt(0.25 / DP)
      }
    }, by = seg_id]$V1
  }
  if (length(z) < ALLELIC_MIN_SITES_FOR_PHI) {                  # every site about 1/2
    if (nrow(h) < ALLELIC_MIN_SITES_FOR_PHI) return(1)
    z <- (h$allele_ratio - 0.5) / sqrt(0.25 / h$DP)
  }
  max(1, stats::mad(z, center = 0)^2)
}

#' The allelic series of a set of heterozygous sites
#'
#' Adds `major` (the larger read share, `max(ratio, 1 - ratio)`), `balanced_major` (what a balanced site is lifted to
#' by mirroring alone at its depth: `1/2 + 0.798 sqrt(phi / (4 depth))`) and `imbalance = major - balanced_major`,
#' which is zero on average at balance whatever the depth and positive under imbalance.
#'
#' @param het data.table with `allele_ratio` and `DP`; modified by reference.
#' @param phi Overdispersion from [allelic_overdispersion()].
#' @return `het`, with the three columns.
#' @noRd
allelic_series <- function(het, phi) {
  het[, major := pmax(allele_ratio, 1 - allele_ratio)]
  het[, balanced_major := 0.5 + FOLDED_NORMAL_MEAN * sqrt(phi / (4 * DP))]
  het[, imbalance := major - balanced_major]
  het
}

#' Breakpoints from allelic imbalance
#'
#' Heterozygous sites (`site_class == "het"`) on the autosomes, and on X for a female sample, in genomic order per
#' chromosome; the `imbalance` of [allelic_series()] is smoothed as the log ratios are ([cbs_smooth()]) and segmented
#' by [cbs_changepoints()] over the sites' positions with `min_span = ALLELIC_MIN_SPAN` and the segmentation's gap
#' rule. A breakpoint lies between two consecutive heterozygous sites, and that interval is what is returned.
#'
#' @param snp_table Classified SNP table (`site_class`, `chromosome`, `start`, `allele_ratio`, `DP`).
#' @param sex `"male"`, `"female"` or `NA`; X is included for `"female"` only.
#' @param alpha Significance level, as for the log2 pass.
#' @param nperm Permutations.
#' @param min_span Least span of a piece.
#' @param max_gap The gap rule of the segmentation (see [run_cbs()]).
#' @param segments The log2 segments (`chromosome`, `start_pos`, `end_pos`) the overdispersion is measured within;
#'   `NULL` measures it over every site about 1/2.
#' @return List: `breakpoints` (data.table `chromosome`, `lo`, `hi` (positions of the flanking sites), `forced`
#'   (`TRUE` for a cut the gap rule made, which is not evidence of imbalance)), `het` (the series, with `major`,
#'   `balanced_major`, `imbalance`), `phi`, `n_het`. `NULL` without heterozygous sites.
#' @noRd
allelic_breakpoints <- function(snp_table, sex = NA_character_, alpha = 0.01, nperm = 10000,
                                min_span = ALLELIC_MIN_SPAN, max_gap = SEGMENT_MAX_GAP, segments = NULL) {
  if (is.null(snp_table) || !"site_class" %in% names(snp_table)) return(NULL)
  het <- data.table::as.data.table(snp_table)[site_class == "het" & !is.na(start) & !is.na(allele_ratio) & !is.na(DP)]
  het[, chromosome := stringr::str_remove(as.character(chromosome), "^chr")]
  keep <- as.character(seq_len(22))
  if (identical(sex, "female")) keep <- c(keep, "X")
  het <- het[chromosome %in% keep]
  if (nrow(het) == 0) return(NULL)
  phi <- allelic_overdispersion(het[chromosome %in% as.character(1:22)], segments)
  het <- allelic_series(het, phi)
  het[, chrom_code := match(chromosome, c(as.character(1:22), "X"))]
  data.table::setorder(het, chrom_code, start)
  bp <- list()
  for (code in unique(het$chrom_code)) {
    h <- het[chrom_code == code]
    if (nrow(h) < 2) next
    pos <- as.numeric(h$start)
    y <- cbs_smooth_pieces(h$imbalance, pos, max_gap)   # each piece between forced gaps on its own
    cuts <- cbs_changepoints(y, alpha = alpha, nperm = nperm, seed = 1000 + code, pos = pos, min_span = min_span,
                             max_gap = max_gap)
    if (length(cuts) == 0) next
    bp[[length(bp) + 1]] <- data.table::data.table(chromosome = h$chromosome[1], lo = pos[cuts], hi = pos[cuts + 1],
                                                   forced = pos[cuts + 1] - pos[cuts] >= max_gap)
  }
  breakpoints <- if (length(bp)) data.table::rbindlist(bp) else
    data.table::data.table(chromosome = character(0), lo = numeric(0), hi = numeric(0), forced = logical(0))
  het[, chrom_code := NULL]
  list(breakpoints = breakpoints, het = het, phi = phi, n_het = nrow(het))
}

#' Allelic summaries per segment
#'
#' For each segment, the heterozygous sites between its genomic bounds: their number, the median major read share and
#' the median `imbalance` (about zero at balance, a little below it since the median of the folded noise lies under
#' its mean; positive under imbalance). Segments without sites get `0` and `NA`.
#'
#' @param segments Segments with `chromosome`, `start_pos`, `end_pos`.
#' @param het The series from [allelic_breakpoints()] (`chromosome`, `start`, `major`, `imbalance`), or `NULL`.
#' @return `segments` with `n_het`, `major_allele_ratio`, `allelic_imbalance`.
#' @noRd
add_allelic_summaries <- function(segments, het) {
  segments[, `:=`(n_het = 0L, major_allele_ratio = NA_real_, allelic_imbalance = NA_real_)]
  if (is.null(het) || nrow(het) == 0 || nrow(segments) == 0) return(segments)
  for (i in seq_len(nrow(segments))) {
    h <- het[chromosome == segments$chromosome[i] & start >= segments$start_pos[i] & start <= segments$end_pos[i]]
    if (nrow(h) == 0) next
    segments[i, `:=`(n_het = nrow(h), major_allele_ratio = round(stats::median(h$major), 4),
                     allelic_imbalance = round(stats::median(h$imbalance), 4))]
  }
  segments
}
