library(testthat)
library(JumbleCNV)

# The quality table (R/qc.R): measurements of the sample's counts, corrected log ratios and fit, in linear fraction
# units; no thresholds, no states. The synthetic targets below are built to known values, so each metric is checked
# against what it must read.

#' A synthetic normalised targets table: `n` target bins per gene over `genes`, Poisson counts at `depth` around the
#' reference expectation, flat corrected log2 with Gaussian scatter `sd`, plus optional X and Y bins.
synthetic_targets <- function(genes = paste0("G", 1:12), n = 30, depth = 2000, sd = 0.05, seed = 1,
                              x_level = NULL, y_level = NULL, gc_slope = 0) {
  set.seed(seed)
  tg <- data.table::rbindlist(lapply(seq_along(genes), function(i) {
    data.table::data.table(chromosome = as.character(i), start = seq(1e6, by = 1000, length.out = n),
                           gene = genes[i], gc = stats::runif(n, 0.35, 0.65))
  }))
  tg[, end := start + 199]
  tg[, is_target := TRUE][, is_tiled := FALSE][, backbone_weight := 1]
  tg[, refmedian := log2(depth)]
  tg[, count := stats::rpois(.N, depth)]
  tg[, rawLR := log2(pmax(count, 1))]
  tg[, log2 := stats::rnorm(.N, 0, sd) + gc_slope * (gc - 0.5)]
  if (!is.null(x_level)) {
    x <- data.table::data.table(chromosome = "X", start = seq(10e6, by = 1e6, length.out = 60), gene = NA_character_,
                                gc = 0.45)
    x[, end := start + 199][, is_target := TRUE][, is_tiled := FALSE][, backbone_weight := 0]
    x[, refmedian := log2(depth)][, count := stats::rpois(.N, depth * 2^x_level)][, rawLR := log2(pmax(count, 1))]
    x[, log2 := stats::rnorm(.N, x_level, sd)]
    tg <- data.table::rbindlist(list(tg, x), use.names = TRUE)
  }
  if (!is.null(y_level)) {
    y <- data.table::data.table(chromosome = "Y", start = seq(3e6, by = 1e6, length.out = 10), gene = NA_character_,
                                gc = 0.45)
    y[, end := start + 199][, is_target := TRUE][, is_tiled := FALSE][, backbone_weight := 0]
    y[, refmedian := log2(depth)][, count := stats::rpois(.N, depth * 2^y_level)][, rawLR := log2(pmax(count, 1))]
    y[, log2 := stats::rnorm(.N, y_level, sd)]
    tg <- data.table::rbindlist(list(tg, y), use.names = TRUE)
  }
  tg[]
}

QC_COLUMNS <- c("sample", "bam_file", "reference_file", "snp_vcf", "somatic_vcf", "median_target_count",
                "noise", "noise_expected", "noise_residual", "gc_bias_raw", "gc_bias_residual", "waviness",
                "dropout_fraction", "fitted_components")

test_that("the table always has its columns, NA where an input is missing", {
  tiny <- data.table::data.table(chromosome = "1", start = 100, end = 200, mid = 150, count = 100, gc = 0.4, log2 = 0,
                                 is_target = TRUE)
  qc <- compute_qc_metrics(tiny, "test.bam", "ref.RDS")
  expect_identical(names(qc), QC_COLUMNS)
  expect_true(is.na(qc$noise) && is.na(qc$gc_bias_raw) && is.na(qc$waviness) && is.na(qc$dropout_fraction))
  expect_true(is.na(qc$fitted_components))
  expect_identical(qc$bam_file, "test.bam")
})

test_that("noise reads the Poisson floor when the counts are Poisson and nothing else varies", {
  tg <- synthetic_targets(depth = 2000, sd = 0)
  # the corrected log2 is here the Poisson log count itself, so noise must equal the expected floor
  tg[, log2 := rawLR - refmedian]
  qc <- compute_qc_metrics(tg, "b", "r")
  expect_equal(qc$noise, qc$noise_expected, tolerance = 0.15)
  expect_lt(qc$noise_residual, 0.5 * qc$noise)
  # the floor at depth 2000 is near 0.6745 * sqrt(2 / 2000) / ln 2 in log2, linearised
  expect_equal(qc$noise_expected, 2^(0.6745 * sqrt(2 / 2000) / log(2)) - 1, tolerance = 0.1)
})

test_that("noise beyond the floor is the scatter added to the counts, in the same units", {
  tg <- synthetic_targets(depth = 2000, sd = 0.10)
  qc <- compute_qc_metrics(tg, "b", "r")
  expect_gt(qc$noise, qc$noise_expected)
  # Gaussian scatter of 0.10 in log2 gives a MAPD of 0.6745 * sqrt(2) * 0.10, linearised
  expect_equal(qc$noise_residual, 2^(0.6745 * sqrt(2) * 0.10) - 1, tolerance = 0.2)
  expect_equal(noise_beyond(0.05, 0.05), 0)
  expect_equal(noise_beyond(0.03, 0.05), 0)
  expect_equal(noise_beyond(0.05, 0.03), sqrt(0.05^2 - 0.03^2), tolerance = 1e-3)
  expect_true(is.na(noise_beyond(NA_real_, 0.03)))
})

test_that("GC bias is the spread of the curve, raw from the counts and residual from the corrected log2", {
  flat <- compute_qc_metrics(synthetic_targets(sd = 0.02), "b", "r")
  expect_lt(flat$gc_bias_residual, 0.05)
  # a slope of 1 log2 unit per unit GC over GC 0.35 to 0.65 is a spread of about 0.3 log2 between the 5th and 95th
  # percentiles, 0.23 as a fraction
  sloped <- compute_qc_metrics(synthetic_targets(sd = 0.02, gc_slope = 1), "b", "r")
  expect_gt(sloped$gc_bias_residual, 0.15)
  expect_lt(sloped$gc_bias_residual, 0.35)
  # raw bias lives in the counts: scale them by GC
  tg <- synthetic_targets(sd = 0.02)
  tg[, count := stats::rpois(.N, 2000 * 2^(1.5 * (gc - 0.5)))][, rawLR := log2(pmax(count, 1))]
  raw <- compute_qc_metrics(tg, "b", "r")
  expect_gt(raw$gc_bias_raw, 0.25)
  expect_lt(raw$gc_bias_residual, 0.05)
})

test_that("waviness sees slow wander within a gene and not the bin noise", {
  flat <- compute_qc_metrics(synthetic_targets(sd = 0.02), "b", "r")
  expect_lt(flat$waviness, 0.03)
  wavy <- synthetic_targets(sd = 0.02)
  wavy[, log2 := log2 + 0.2 * sin(seq_len(.N) / 4), by = gene]     # a wave of amplitude 0.2 across each gene
  qc <- compute_qc_metrics(wavy, "b", "r")
  expect_gt(qc$waviness, 0.08)
  # one gene with a breakpoint does not move the median over genes
  one <- synthetic_targets(sd = 0.02)
  one[gene == "G1" & start > 1.015e6, log2 := log2 - 1]
  expect_lt(compute_qc_metrics(one, "b", "r")$waviness, 0.03)
  # without genes, windows of 15 bins are used
  nogene <- synthetic_targets(sd = 0.02)[, gene := NA_character_]
  expect_true(is.finite(compute_qc_metrics(nogene, "b", "r")$waviness))
})

test_that("dropout is the backbone-weighted share of bins far below the reference's expectation", {
  tg <- synthetic_targets()
  expect_lt(compute_qc_metrics(tg, "b", "r")$dropout_fraction, 0.01)
  tg[gene %in% c("G1", "G2"), `:=`(count = stats::rpois(.N, 400), rawLR = log2(pmax(stats::rpois(.N, 400), 1)))]
  qc <- compute_qc_metrics(tg, "b", "r")
  expect_equal(qc$dropout_fraction, 2 / 12, tolerance = 0.02)
  # the weights count: halve the weight of the dropped genes and the share halves
  tg[gene %in% c("G1", "G2"), backbone_weight := 0.5]
  expect_equal(compute_qc_metrics(tg, "b", "r")$dropout_fraction, 1 / 11, tolerance = 0.02)
  # bins of weight 0 (the sex chromosomes) are left out, however far below the reference they are
  low_x <- synthetic_targets(x_level = -1.5, y_level = -3)
  expect_identical(compute_qc_metrics(low_x, "b", "r")$dropout_fraction,
                   compute_qc_metrics(synthetic_targets(), "b", "r")$dropout_fraction)
})

test_that("the fitted component count is carried from the fit to the table", {
  qc <- compute_qc_metrics(synthetic_targets(), "b", "r", fitted_components = 7L)
  expect_identical(qc$fitted_components, 7L)
  expect_true(is.na(compute_qc_metrics(synthetic_targets(), "b", "r")$fitted_components))
  y <- stats::rnorm(200); X <- cbind(intercept = 1, refmedian = stats::rnorm(200), PC1 = stats::rnorm(200), PC2 = stats::rnorm(200))
  expect_identical(attr(fit_l1_tv(y, X), "n_components"), 2L)
  expect_identical(attr(fit_robust_joint(y, X), "n_components"), 2L)
})

test_that("a run writes the measurements and the SNP measures, and no copy of the manifest", {
  td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
  if (td == "") td <- "inst/testdata/gene_panel"
  skip_if(!file.exists(file.path(td, "reference.RDS")), "Fixture not found")
  out <- tempfile(); dir.create(out)
  suppressMessages(run_jumble(file.path(td, "samples", "test_sample_1.counts.RDS"), file.path(td, "reference.RDS"),
                              output_dir = out, snp_vcf = file.path(td, "samples", "test_sample_1.vcf.gz")))
  qc <- data.table::fread(file.path(out, "test_sample_1.qc.csv"))
  expect_identical(names(qc), c(setdiff(QC_COLUMNS, c("bam_file", "reference_file", "snp_vcf", "somatic_vcf")),
                                "allele_overdispersion", "sex_from_snps"))
  expect_true(is.na(qc$sex_from_snps))                              # chromosomes 1 and 2 only
  expect_true(all(is.finite(c(qc$noise, qc$noise_expected, qc$noise_residual, qc$gc_bias_raw, qc$gc_bias_residual,
                              qc$waviness, qc$dropout_fraction))))
  expect_identical(qc$fitted_components, 5L)                       # the fixture reference has five samples
  expect_false(any(c("gc_bias", "sex", "het_snps", "hom_snps", "het_sites", "homalt_sites", "somatic_snvs",
                     "somatic_indels") %in% names(qc)))
})
