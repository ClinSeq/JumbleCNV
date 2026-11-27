library(testthat)
library(JumbleCNV)

# Agreement with the baseline in tests/testthat/baseline/ (inst/scripts/make_test_baselines.R), made from the synthetic
# fixtures. Tolerances are widened only with a stated reason.

TOL <- list(
  log2_abs = 1e-8,          # the rlm path: own Huber IRLS against MASS::rlm
  breakpoint_bins = 1L,     # a baseline breakpoint is matched within this many bins
  breakpoint_share = 0.95,  # share of baseline breakpoints that must be matched
  segment_mean_abs = 0.05,  # segment medians, matched by overlap
  feature_abs = 1e-8        # retained copy-number features per tumour-fraction row
)

baseline_dir <- function() testthat::test_path("baseline")
fixture_dir <- function() {
  d <- system.file("testdata", "gene_panel", package = "JumbleCNV")
  if (d == "") d <- "inst/testdata/gene_panel"
  d
}
read_baseline <- function(name) {
  x <- data.table::fread(file.path(baseline_dir(), name), na.strings = "NA")
  if ("chromosome" %in% names(x)) x[, chromosome := as.character(chromosome)]
  x
}

run_sample <- function(sample, correction) {
  as_chr <- function(x) { if ("chromosome" %in% names(x)) x[, chromosome := as.character(chromosome)]; x }
  td <- fixture_dir()
  vcf <- file.path(td, "samples", paste0(sample, ".vcf.gz"))
  if (!file.exists(vcf)) vcf <- NULL
  out <- tempfile(); dir.create(out)
  set.seed(20261007)
  suppressMessages(run_jumble(file.path(td, "samples", paste0(sample, ".counts.RDS")), file.path(td, "reference.RDS"),
                              output_dir = out, snp_vcf = vcf, correction = correction))
  list(targets = as_chr(data.table::fread(file.path(out, paste0(sample, ".jumble.csv")))),
       segments = as_chr(data.table::fread(file.path(out, paste0(sample, ".cns")))),
       features = if (file.exists(file.path(out, paste0(sample, ".cn_features.csv"))))
         data.table::fread(file.path(out, paste0(sample, ".cn_features.csv"))) else NULL)
}

# breakpoints as the bin index after which a new segment starts, per chromosome
breakpoints <- function(targets) {
  t <- targets[!is.na(segment)][order(bin)]
  t[, .(bin, chromosome, segment)][, new := c(TRUE, segment[-1] != segment[-.N]), by = chromosome][new == TRUE & bin != min(bin), .(chromosome, bin)]
}

for (sample in c("test_sample_1", "test_sample_2")) {
  for (correction in c("optim", "rlm")) {
    test_that(sprintf("%s with the %s correction agrees with the 0.7 baseline", sample, correction), {
      prefix <- paste0(sample, ".", correction, ".")
      b_targets <- read_baseline(paste0(prefix, "targets.tsv"))
      r <- run_sample(sample, correction)
      cur <- r$targets[order(bin)]
      expect_equal(nrow(cur), nrow(b_targets))

      # normalised log2 per bin
      expect_equal(cur$log2, b_targets$log2, tolerance = TOL$log2_abs, info = "log2 per bin")
      expect_equal(cur$log2_short, b_targets$log2_short, tolerance = TOL$log2_abs, info = "log2_short per bin")

      # segmentation: baseline breakpoints matched within TOL$breakpoint_bins bins
      bp_base <- breakpoints(b_targets); bp_cur <- breakpoints(cur)
      if (nrow(bp_base) > 0) {
        matched <- vapply(seq_len(nrow(bp_base)), function(i) {
          cand <- bp_cur[chromosome == bp_base$chromosome[i]]$bin
          length(cand) > 0 && min(abs(cand - bp_base$bin[i])) <= TOL$breakpoint_bins
        }, logical(1))
        expect_gte(mean(matched), TOL$breakpoint_share)
      }
      expect_lte(abs(nrow(bp_cur) - nrow(bp_base)), max(1L, ceiling(0.05 * nrow(bp_base))))

      # segment medians: each baseline segment matched to the current segment covering its midpoint
      b_seg <- read_baseline(paste0(prefix, "segments.tsv"))
      c_seg <- r$segments
      for (i in seq_len(nrow(b_seg))) {
        mid <- (b_seg$start[i] + b_seg$end[i]) / 2
        hit <- c_seg[chromosome == b_seg$chromosome[i] & start <= mid & end >= mid]
        if (nrow(hit) == 1) expect_lt(abs(hit$log2 - b_seg$log2[i]), TOL$segment_mean_abs)
      }

    })
  }
}
