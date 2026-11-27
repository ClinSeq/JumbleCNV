library(testthat)
library(JumbleCNV)

# The package fixtures are synthetic (data-raw/make_synthetic_fixtures.R) with copy-number events planted at stated
# tumour fractions; inst/testdata/gene_panel/truth/ records what was planted. These tests assert that the pipeline
# recovers the planted events. Log2 contrasts are measured against the sample's unaffected target bins, because the
# panel is small and half of it is altered, which shifts the centring of absolute log2 values.

fixture_dir <- function() {
  d <- system.file("testdata", "gene_panel", package = "JumbleCNV")
  if (d == "") d <- "inst/testdata/gene_panel"
  d
}

run_fixture_sample <- function(sample_id, with_vcf) {
  td <- fixture_dir()
  skip_if(!file.exists(file.path(td, "reference.RDS")), "Fixture reference not found")
  vcf <- if (with_vcf) file.path(td, "samples", paste0(sample_id, ".vcf.gz")) else NULL
  out <- tempfile(); dir.create(out)
  res <- suppressMessages(run_jumble(
    bam_file = file.path(td, "samples", paste0(sample_id, ".counts.RDS")),
    reference_file = file.path(td, "reference.RDS"),
    output_dir = out, snp_vcf = vcf
  ))
  list(res = res, out = out, targets = data.table::as.data.table(res$targets)[is_target == TRUE])
}

event_contrasts <- function(targets, events) {
  ev_gr <- GenomicRanges::GRanges(as.character(events$chromosome), IRanges::IRanges(events$start, events$end))
  t_gr <- GenomicRanges::GRanges(as.character(targets$chromosome), IRanges::IRanges(targets$start, targets$end))
  in_event <- IRanges::overlapsAny(t_gr, ev_gr)
  baseline <- stats::median(targets$log2[!in_event], na.rm = TRUE)
  events[, observed_contrast := vapply(seq_len(.N), function(i) {
    hit <- IRanges::overlapsAny(t_gr, ev_gr[i])
    stats::median(targets$log2[hit], na.rm = TRUE) - baseline
  }, numeric(1))]
  events[, n_bins := vapply(seq_len(.N), function(i) sum(IRanges::overlapsAny(t_gr, ev_gr[i])), integer(1))]
  events
}

test_that("planted copy-number events are recovered in test_sample_1 (tumour fraction 0.6)", {
  td <- fixture_dir()
  truth <- data.table::fread(file.path(td, "truth", "planted_events.tsv"))[sample == "test_sample_1"]
  r <- run_fixture_sample("test_sample_1", with_vcf = TRUE)
  ev <- event_contrasts(r$targets, truth)

  expect_true(all(ev$n_bins >= 10), info = "every planted event covers at least ten target bins")
  # each event's log2 contrast within 0.35 of the planted expectation
  expect_true(all(abs(ev$observed_contrast - ev$expected_log2) < 0.35),
    info = paste(sprintf("%s: observed %.2f expected %.2f", ev$label, ev$observed_contrast, ev$expected_log2), collapse = "; "))
  # ordering: homozygous deletion below single-copy loss, below baseline, below amplification
  del <- ev[tumour_copies == 0]$observed_contrast
  loss <- ev[tumour_copies == 1]$observed_contrast
  amp <- ev[tumour_copies == 10]$observed_contrast
  expect_lt(del, loss); expect_lt(loss, -0.2); expect_gt(amp, 1.0)
  # segmentation separates the events
  seg <- data.table::as.data.table(r$res$segments)
  expect_gte(nrow(seg), 3)
})

test_that("planted allelic imbalance is visible in test_sample_1's SNPs", {
  td <- fixture_dir()
  truth <- data.table::fread(file.path(td, "truth", "planted_events.tsv"))[sample == "test_sample_1"]
  r <- run_fixture_sample("test_sample_1", with_vcf = TRUE)
  snps <- data.table::fread(file.path(r$out, "test_sample_1.jumble_snps.csv"))
  expect_gt(nrow(snps), 300)

  het <- snps[allele_ratio > 0.1 & allele_ratio < 0.9]
  het_gr <- GenomicRanges::GRanges(as.character(het$chromosome), IRanges::IRanges(het$start, het$start))
  region <- function(lbl) {
    e <- truth[grepl(lbl, label)]
    IRanges::overlapsAny(het_gr, GenomicRanges::GRanges(as.character(e$chromosome), IRanges::IRanges(e$start, e$end)))
  }
  in_loh <- region("LOH"); in_amp <- region("amplification"); in_del <- region("homozygous deletion")
  deviation <- abs(het$allele_ratio - 0.5)
  expect_gt(sum(in_loh), 30); expect_gt(sum(!in_loh & !in_amp & !in_del), 60)
  expect_gt(mean(deviation[in_loh]), 0.15)                       # planted major-allele fraction 0.71
  expect_gt(mean(deviation[in_amp]), 0.25)                       # planted major-allele fraction 0.85
  expect_lt(mean(deviation[!in_loh & !in_amp & !in_del]), 0.10)  # balanced elsewhere

  # homozygous-alternate sites were planted at 35 % of sites; they are classed as such
  expect_gte(nrow(snps[allele_ratio > 0.75 & DP >= 20]), 50)
  expect_gte(nrow(snps[site_class == "hom_alt"]), 50)
  qc <- data.table::fread(file.path(r$out, "test_sample_1.qc.csv"))

  hrd <- data.table::fread(file.path(r$out, "test_sample_1.jumble_hrd.csv"))
  expect_equal(nrow(hrd), 100)
  expect_identical(names(hrd), c("fraction", jumble_hrd_cancer_types(), "calibrated", "at_supplied_fraction"))
  expect_false(any(c("loh", "tai", "transitions", "predicted_gis", "local_gain", "local_loss", "focal_gain") %in% names(hrd)))
  expect_false(file.exists(file.path(r$out, "test_sample_1.cn_features.csv")))
})

test_that("planted copy-number events are recovered in test_sample_2 (tumour fraction 0.3, no VCF)", {
  td <- fixture_dir()
  truth <- data.table::fread(file.path(td, "truth", "planted_events.tsv"))[sample == "test_sample_2"]
  r <- run_fixture_sample("test_sample_2", with_vcf = FALSE)
  ev <- event_contrasts(r$targets, truth)
  expect_true(all(abs(ev$observed_contrast - ev$expected_log2) < 0.35),
    info = paste(sprintf("%s: observed %.2f expected %.2f", ev$label, ev$observed_contrast, ev$expected_log2), collapse = "; "))
  expect_lt(ev[tumour_copies == 0]$observed_contrast, -0.3)
  expect_gt(ev[tumour_copies == 4]$observed_contrast, 0.15)
  expect_false(file.exists(file.path(r$out, "test_sample_2.jumble_snps.csv")))
})

test_that("the fixture counts are the fragment-midpoint counts of all proper pairs in the fixture BAM", {
  # The flag mask drops a read only when every bit of the mask
  # is set, so flag 2816 (secondary + QC-fail + supplementary) excludes nothing that occurs in practice, and duplicate
  # and QC-fail pairs are counted like any other proper pair.
  td <- fixture_dir()
  frags <- data.table::fread(text = readLines(gzfile(file.path(td, "truth", "test_sample_1_fragments.tsv.gz"))))
  counts <- readRDS(file.path(td, "samples", "test_sample_1.counts.RDS"))
  pairs <- frags[flag_class %in% c("ok", "duplicate", "qcfail")]
  mid <- pairs$start + pairs$length %/% 2L
  mid_gr <- GenomicRanges::GRanges(as.character(pairs$chromosome), IRanges::IRanges(mid, mid))
  all_pairs_count <- GenomicRanges::countOverlaps(counts$ranges, mid_gr)
  ok_only <- frags[flag_class == "ok"]
  ok_gr <- GenomicRanges::GRanges(as.character(ok_only$chromosome),
                                  IRanges::IRanges(ok_only$start + ok_only$length %/% 2L, ok_only$start + ok_only$length %/% 2L))
  ok_count <- GenomicRanges::countOverlaps(counts$ranges, ok_gr)

  expect_lt(abs(sum(counts$count) - nrow(pairs)) / nrow(pairs), 0.001)     # every proper pair counted once
  expect_gt(mean(counts$count == all_pairs_count), 0.95)                   # bamsignals' half-base shift on even
  expect_lt(mean(abs(counts$count - all_pairs_count)), 0.1)                # template lengths moves a few edge cases
  expect_gt(mean(counts$count - ok_count), 1)                              # flagged pairs (5 %) are in the counts
})
