#' Compute Quality Control Metrics
#'
#' The sample-level quality table (`docs/QC_METRICS.md`, `docs/METHODS.md` 8). Every measurement is a property of the
#' sample's own counts, its corrected log ratios or the fit that produced them, in linear fraction units where it is a
#' measurement. `run_jumble()` appends `allele_overdispersion` and `sex_from_snps`.
#'
#' @param targets Targets data.table after normalization (counts, `gc`, `rawLR`, `refmedian`, `log2`,
#'   `backbone_weight`, `gene`, `is_target`, `is_tiled`), in genomic order.
#' @param bam_file Path to the input BAM or counts file.
#' @param reference_file Path to the reference file.
#' @param snp_vcf Path to the SNP VCF (optional; recorded only).
#' @param somatic_vcf Path to the somatic VCF (optional; recorded only).
#' @param sample_name Sample name.
#' @param fitted_components Reference components the joint fit used (from `normalize_sample()`), else `NA`.
#' @return A one-row data.table: the sample and input file names, then the measurements.
#' @importFrom data.table data.table
#' @noRd
compute_qc_metrics <- function(targets, bam_file, reference_file,
                               snp_vcf = NULL, somatic_vcf = NULL,
                               sample_name = NULL,
                               fitted_components = NA_integer_) {
  sample_name <- if (!is.null(sample_name)) sample_name else NA_character_
  qc <- data.table(
    sample         = sample_name,
    bam_file       = if (!is.null(bam_file)) basename(bam_file) else NA_character_,
    reference_file = if (!is.null(reference_file)) basename(reference_file) else NA_character_,
    snp_vcf        = if (!is.null(snp_vcf)) basename(snp_vcf) else NA_character_,
    somatic_vcf    = if (!is.null(somatic_vcf)) basename(somatic_vcf) else NA_character_
  )
  target_bins <- targets[is_target == TRUE]

  qc$median_target_count <- if (nrow(target_bins) > 0) median(target_bins$count, na.rm = TRUE) else NA_real_
  qc$noise <- compute_noise(target_bins)
  qc$noise_expected <- compute_noise_expected(target_bins)
  qc$noise_residual <- noise_beyond(qc$noise, qc$noise_expected)
  qc$gc_bias_raw <- compute_gc_bias(targets, raw = TRUE)
  qc$gc_bias_residual <- compute_gc_bias(targets, raw = FALSE)
  qc$waviness <- compute_waviness(target_bins)
  qc$dropout_fraction <- compute_dropout_fraction(target_bins)
  qc$fitted_components <- if (length(fitted_components) == 1 && is.finite(fitted_components)) as.integer(fitted_components) else NA_integer_
  qc
}

#' Noise: Linearized Median Absolute Pairwise Difference
#'
#' `2^median(|diff(log2)|) - 1` over adjacent target bins in genomic order: the bin-to-bin scatter as a fraction of the
#' signal. Chromosome boundaries and real breakpoints are among the pairs, as in every MAPD.
#' @return The noise as a fraction, or `NA` with fewer than two bins.
#' @noRd
compute_noise <- function(target_bins) {
  if (nrow(target_bins) < 2 || !"log2" %in% names(target_bins)) return(NA_real_)
  valid_log2 <- target_bins$log2[is.finite(target_bins$log2)]
  if (length(valid_log2) < 2) return(NA_real_)
  round(2^median(abs(diff(valid_log2))) - 1, 4)
}

#' Noise Expected from Read Sampling Alone
#'
#' The MAPD a sample would show if its counts were Poisson at their observed depths and nothing else varied: the
#' median over adjacent target-bin pairs of `0.6745 * sqrt(1 / c1 + 1 / c2) / ln 2` (the median absolute difference of
#' two independent log2 counts, delta-method), linearized like `compute_noise()`.
#' @return The expected noise as a fraction, or `NA` with fewer than two bins.
#' @noRd
compute_noise_expected <- function(target_bins) {
  if (nrow(target_bins) < 2 || !all(c("count", "log2") %in% names(target_bins))) return(NA_real_)
  ok <- is.finite(target_bins$log2) & is.finite(target_bins$count)
  cnt <- pmax(target_bins$count[ok], 1)
  if (length(cnt) < 2) return(NA_real_)
  c1 <- cnt[-length(cnt)]; c2 <- cnt[-1]
  mapd <- median(0.6745 * sqrt(1 / c1 + 1 / c2) / log(2))
  round(2^mapd - 1, 4)
}

#' Noise Beyond the Read-Sampling Floor
#'
#' The two add in variance, so the excess in the same fraction units is `sqrt(max(0, noise^2 - expected^2))`; 0 at
#' or below the floor.
#' @return The residual noise as a fraction, or `NA` when either input is.
#' @noRd
noise_beyond <- function(noise, expected) {
  if (!is.finite(noise) || !is.finite(expected)) return(NA_real_)
  round(sqrt(max(noise^2 - expected^2, 0)), 4)
}

#' GC Bias as the Spread of a Smooth Curve
#'
#' A robust locally weighted smooth (`lowess`, span 0.5) of a log ratio against GC on the backbone bins, evaluated
#' between the assay's own 5th and 95th GC percentiles; the spread of the curve, as a fraction (`2^spread - 1`). Raw:
#' the log ratio to the reference median (`rawLR - refmedian`), the library's bias. Residual: the corrected `log2`.
#' In log-ratio units the figure does not depend on bin length or depth, and over
#' the assay's own GC range it is comparable between a panel and a whole genome.
#' @param targets Targets data.table with `gc`, `backbone_weight` and the log-ratio columns.
#' @param raw `TRUE` for the raw log ratio, `FALSE` for the corrected one.
#' @return The spread of the curve as a fraction, or `NA` with fewer than 50 usable bins.
#' @noRd
compute_gc_bias <- function(targets, raw = TRUE) {
  need <- if (raw) c("gc", "rawLR", "refmedian") else c("gc", "log2")
  if (!all(need %in% names(targets))) return(NA_real_)
  w <- if ("backbone_weight" %in% names(targets)) targets$backbone_weight else rep(1, nrow(targets))
  y <- if (raw) targets$rawLR - targets$refmedian else targets$log2
  ok <- is.finite(y) & is.finite(targets$gc) & is.finite(w) & w > 0
  if (sum(ok) < 50 || length(unique(targets$gc[ok])) < 5) return(NA_real_)
  x <- targets$gc[ok]; y <- y[ok]
  sm <- stats::lowess(x, y, f = 0.5, iter = 3)
  q <- stats::quantile(x, c(0.05, 0.95))
  inside <- sm$x >= q[1] & sm$x <= q[2]
  if (sum(inside) < 2) return(NA_real_)
  round(2^(max(sm$y[inside]) - min(sm$y[inside])) - 1, 4)
}

#' Waviness: Slow Wander Within a Gene
#'
#' For each region (the target bins of one `gene` value) with at least ten bins, the standard deviation of the running
#' median (k = 5) of the corrected log2 across the region: most of the bin-to-bin scatter is smoothed away and what
#' remains is the wander at the scale of the gene, which is what disturbs a gene-level call. Reported as the
#' bin-count-weighted median over regions, as a fraction (`2^sd - 1`). Where fewer than five such regions exist (a
#' reference without gene annotation, for example) the regions are consecutive windows of 15 target bins in genomic
#' order. The median over regions is robust to the few that hold a real focal breakpoint. A running median of five
#' passes about half of the bin noise, so a shallow sample reads a waviness of roughly half its `noise` even when its
#' profile is flat; megabase-scale waviness shows in the profile plot, not here.
#' @return The waviness as a fraction, or `NA` with fewer than ten usable bins.
#' @noRd
compute_waviness <- function(target_bins) {
  if (nrow(target_bins) < 5 || !"log2" %in% names(target_bins)) return(NA_real_)
  w_dt <- target_bins[is.finite(log2)]
  if (nrow(w_dt) < 5) return(NA_real_)
  w_dt <- data.table::copy(w_dt)
  if ("gene" %in% names(w_dt)) w_dt[, region := as.character(gene)] else w_dt[, region := NA_character_]
  w_dt[is.na(region) | region == "", region := NA_character_]
  n_regions <- if (any(!is.na(w_dt$region))) w_dt[!is.na(region), .N, by = region][N >= 10, .N] else 0L
  if (n_regions < 5) w_dt[, region := paste0("w", (seq_len(.N) - 1) %/% 15)]
  stats <- w_dt[!is.na(region), {
    n <- .N
    list(N = n, sd_smoothed = if (n >= 10) stats::sd(stats::runmed(log2, k = 5)) else NA_real_)
  }, by = region][is.finite(sd_smoothed) & N >= 10]
  if (nrow(stats) == 0) return(NA_real_)
  round(2^weighted_median(stats$sd_smoothed, stats$N) - 1, 4)
}

#' Dropout: Target Bins Far Below the Reference's Expectation
#'
#' The backbone-weighted share of autosomal target bins whose count is below half of what the reference expects for
#' that bin (raw log ratio to the reference median below -1). Bins of weight 0, those on the sex chromosomes, are left
#' out. The reference already knows which bins are always shallow, so a bin counts only when this sample lost coverage
#' where the assay normally has it. Real homozygous deletions are a negligible share of bins.
#' @return The weighted share, or `NA` with fewer than ten usable bins.
#' @noRd
compute_dropout_fraction <- function(target_bins) {
  if (!all(c("rawLR", "refmedian") %in% names(target_bins))) return(NA_real_)
  lr <- target_bins$rawLR - target_bins$refmedian
  w <- if ("backbone_weight" %in% names(target_bins)) target_bins$backbone_weight else rep(1, nrow(target_bins))
  ok <- is.finite(lr) & is.finite(w) & w > 0
  if (sum(ok) < 10) return(NA_real_)
  round(sum(w[ok] * (lr[ok] < -1)) / sum(w[ok]), 4)
}

#' Write the quality table
#' @return The output path, invisibly.
#' @noRd
write_qc_metrics <- function(qc_metrics, output_file) {
  fwrite(qc_metrics, output_file, sep = ",", quote = TRUE)
  message("QC metrics saved to: ", output_file)
  invisible(output_file)
}
