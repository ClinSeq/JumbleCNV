library(testthat)
library(JumbleCNV)

# Fixtures derived from a separate synthetic panel set (inst/testdata/engine_synthetic, README.md): the reference
# is rebuilt from the synthetic normals, and the whole run is exercised on tumours in
# both SNP input modes, with the per-segment and per-site outputs checked.

engine_dir <- function() {
  td <- system.file("testdata", "engine_synthetic", package = "JumbleCNV")
  if (td == "") td <- "inst/testdata/engine_synthetic"
  skip_if(!file.exists(file.path(td, "reference.RDS")), "engine_synthetic fixtures not found")
  td
}

run_engine_sample <- function(td, nm, with_normal = FALSE, tumour_fraction = NULL) {
  out <- tempfile(); dir.create(out)
  res <- suppressMessages(suppressWarnings(run_jumble(
    file.path(td, "samples", paste0(nm, ".counts.RDS")), file.path(td, "reference.RDS"), output_dir = out,
    snp_vcf = file.path(td, "samples", paste0(nm, ".vcf.gz")),
    somatic_vcf = file.path(td, "samples", paste0(nm, ".somatic.vcf.gz")),
    normal_sample = if (with_normal) paste0(nm, "_N") else NULL, tumour_fraction = tumour_fraction,
    annotation_mode = "none")))
  list(out = out, res = res, qc = data.table::fread(file.path(out, paste0(nm, ".qc.csv"))))
}

test_that("the reference is rebuilt from the synthetic normals with the same bins as the shipped one", {
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg19")
  td <- engine_dir()
  normals <- list.files(file.path(td, "reference"), pattern = "\\.counts\\.RDS$", full.names = TRUE)
  expect_length(normals, 6)
  out <- tempfile(fileext = ".RDS")
  ref <- suppressMessages(build_reference(normals, annotation_source = file.path(td, "annotation_stub.RDS"), genome = "hg19", output_file = out))
  shipped <- readRDS(file.path(td, "reference.RDS"))
  expect_identical(length(ref$ranges), length(shipped$ranges))
  expect_identical(GenomicRanges::start(ref$ranges), GenomicRanges::start(shipped$ranges))
  expect_identical(as.character(GenomicRanges::seqnames(ref$ranges)), as.character(GenomicRanges::seqnames(shipped$ranges)))
  expect_length(ref$samples, 6)
  expect_identical(ref$count_source, "fragment_midpoint")
  expect_identical(ref$genome, "hg19")
  # the bins are the synthetic set's target bins (200 bp) plus Jumble's background bins
  w <- GenomicRanges::width(ref$ranges)
  expect_gt(sum(w == 200), 5000)
  expect_true(all(w[w != 200] > 3e5))
})

test_that("both SNP modes run and the measurements for external estimators are emitted", {
  td <- engine_dir()
  for (nm in c("engine_t1", "engine_t3", "engine_t5", "engine_t8")) {
    for (with_normal in c(FALSE, TRUE)) {
      r <- run_engine_sample(td, nm, with_normal)
      qc <- r$qc
      expect_identical(qc$snp_mode, if (with_normal) "tumour_normal" else "tumour_only")
      expect_true(is.na(qc$tumour_fraction) && is.na(qc$tumour_fraction_source))
      # the tumours carry planted contamination, which moves homozygous sites to ratios of 0.8 to 0.95; with the
      # normal's genotype they stay homozygous, without it they cannot be told from imbalanced heterozygous sites
      # and are classed heterozygous (R/snp_sites.R)
      site_classes <- data.table::fread(file.path(r$out, paste0(nm, ".jumble_snps.csv")))$site_class
      expect_gt(sum(site_classes == "het"), 500)
      expect_gt(sum(site_classes == "hom_alt"), if (with_normal) 300 else 100)
      expect_identical(qc$snp_input, if (with_normal) "normal_genotyped" else "unfiltered")
      expect_true(is.finite(qc$allele_overdispersion) && qc$allele_overdispersion >= 1)
      man <- r$res$manifest
      expect_identical(man[man$item == "snp_mode"]$value, qc$snp_mode)
      expect_identical(man[man$item == "normal_sample"]$value, if (with_normal) paste0(nm, "_N") else NA_character_)
      expect_identical(man[man$item == "snp_vcf_sample"]$value, nm)
      seg <- data.table::fread(file.path(r$out, paste0(nm, ".cns")))
      expect_true(all(c("n_het", "major_allele_ratio", "allelic_imbalance", "breakpoint_source", "breakpoint_lo",
                        "breakpoint_hi") %in% names(seg)))
      expect_gt(nrow(seg), 2)
      expect_true(sum(seg$n_het) > 500)
      snps <- data.table::fread(file.path(r$out, paste0(nm, ".jumble_snps.csv")))
      expect_true(all(c("site_class", "population_af", "segment") %in% names(snps)))
    }
  }
})

test_that("an externally supplied tumour DNA fraction is recorded and flagged on the copy-number feature sweep", {
  td <- engine_dir()
  r <- run_engine_sample(td, "engine_t3", with_normal = TRUE, tumour_fraction = 0.3)
  expect_equal(r$qc$tumour_fraction, 0.3)
  expect_identical(r$qc$tumour_fraction_source, "external")
  man <- r$res$manifest
  expect_identical(man[man$item == "tumour_fraction_supplied"]$value, "0.3")
  hrd <- data.table::fread(file.path(r$out, "engine_t3.jumble_hrd.csv"))
  expect_identical(sum(hrd$at_supplied_fraction), 1L)
  expect_equal(hrd[at_supplied_fraction == TRUE]$fraction, 0.3)
  expect_error(run_jumble(file.path(td, "samples", "engine_t3.counts.RDS"), file.path(td, "reference.RDS"), output_dir = tempfile(),
                          tumour_fraction = 1.5, annotation_mode = "none"), "in \\[0, 1\\]")
})
