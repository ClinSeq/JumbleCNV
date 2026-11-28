library(testthat)
library(JumbleCNV)

# The output files and their columns are a contract (inst/schema/output_schema.md): a
# consumer may rely on them. Adding an optional column appends to these sets; removing or
# renaming one needs a schema version bump.

schema_columns <- list(
  jumble.csv = c("bin", "seqnames", "start", "end", "width", "strand", "sample", "is_target", "type", "is_tiled",
                 "chromosome", "mid", "gene", "bed_name", "gc", "count", "count_short", "band", "backbone_weight",
                 "refmedian", "refmedian_short", "rawLR", "rawLR_short", "log2", "log2_short", "segment", "smooth_log2",
                 "long_median", "local_snp_bg", "maf", "label", "selected_genes"),
  cns = c("chromosome", "start", "end", "band", "gene", "log2", "depth", "probes", "relevance", "n_het",
          "major_allele_ratio", "allelic_imbalance", "breakpoint_source", "breakpoint_lo", "breakpoint_hi"),
  cnr = c("chromosome", "start", "end", "gene", "bed_name", "depth", "log2", "weight", "gc", "count", "type"),
  seg = c("ID", "chrom", "loc.start", "loc.end", "num.mark", "seg.mean", "C"),
  jumble_snps.csv = c("sample", "id", "chromosome", "start", "end", "ref_allele", "alt_allele", "n_alt_alleles", "type",
                      "RD", "AD", "DP", "logDP", "allele_ratio", "snp", "population_af", "bin", "site_class", "segment", "allele_ratio_use"),
  qc.csv = c("sample", "bam_file", "reference_file", "snp_vcf", "somatic_vcf", "median_target_count", "noise",
             "noise_expected", "noise_residual", "gc_bias_raw", "gc_bias_residual", "waviness", "dropout_fraction",
             "fitted_components", "tumour_fraction", "tumour_fraction_source", "snp_mode", "snp_input",
             "allele_overdispersion", "allelic_breakpoints", "sex_from_snps"),
  cn_variability.csv = c("var_gain", "var_loss", "var_focal_gain", "var_focal_loss", "n_bins", "n_arms", "arms_measurable", "bin_mb", "trend_mb"),
  jumble_hrd.csv = c("fraction", "Breast", "Ovary", "Pancreas", "Prostate", "calibrated", "at_supplied_fraction")
)
manifest_items <- c("jumble_version", "output_schema_version", "counts_schema_version", "count_source", "sample", "genome",
                    "input_file", "input_md5", "input_kind", "reference_file", "reference_md5",
                    "reference_bin_definition_md5", "counts_bin_definition_md5", "reference_samples", "reference_built",
                    "reference_annotation", "reference_specimen_types", "reference_assays", "reference_batches", "design", "snp_vcf",
                    "somatic_vcf", "gene_list", "gene_list_md5", "hotspot_list", "hotspot_list_md5", "hrd_model_file", "hrd_model_digest", "jumble_hrd_digest", "tumour_fraction_supplied", "normal_sample", "snp_vcf_sample", "snp_mode", "snp_input", "annotation_mode", "correction", "segmentation_alpha",
                    "exclude_long_fragments", "short_fragment_track", "r_version", "run_time")

fixture_run <- function() {
  td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
  if (td == "") td <- "inst/testdata/gene_panel"
  skip_if(!file.exists(file.path(td, "reference.RDS")), "Fixture not found")
  out <- tempfile(); dir.create(out)
  set.seed(1)
  res <- suppressMessages(run_jumble(file.path(td, "samples", "test_sample_1.counts.RDS"), file.path(td, "reference.RDS"),
                                     output_dir = out, snp_vcf = file.path(td, "samples", "test_sample_1.vcf.gz")))
  list(out = out, res = res, td = td)
}

test_that("the removed copy-number feature table is not written", {
  r <- fixture_run()
  expect_false(file.exists(file.path(r$out, "test_sample_1.cn_features.csv")))
  expect_false(file.exists(file.path(r$out, "test_sample_1.cn_features.png")))
})

test_that("every output file has exactly the documented columns, in order", {
  r <- fixture_run()
  files <- c(jumble.csv = "test_sample_1.jumble.csv", cns = "test_sample_1.cns", cnr = "test_sample_1.cnr",
             seg = "test_sample_1_dnacopy.seg", jumble_snps.csv = "test_sample_1.jumble_snps.csv",
             qc.csv = "test_sample_1.qc.csv",
             cn_variability.csv = "test_sample_1.cn_variability.csv",
             jumble_hrd.csv = "test_sample_1.jumble_hrd.csv")
  for (nm in names(files)) {
    p <- file.path(r$out, files[[nm]])
    expect_true(file.exists(p), info = files[[nm]])
    expect_identical(names(data.table::fread(p)), schema_columns[[nm]], info = files[[nm]])
  }
})

test_that("the run manifest records versions, digests and parameters without paths", {
  r <- fixture_run()
  p <- file.path(r$out, "test_sample_1.manifest.tsv")
  expect_true(file.exists(p))
  m <- data.table::fread(p, colClasses = "character")
  expect_identical(names(m), c("item", "value"))
  expect_identical(m$item, manifest_items)
  v <- setNames(m$value, m$item)
  expect_identical(v[["output_schema_version"]], "8")
  expect_identical(v[["jumble_hrd_digest"]], jumble_hrd_model()$digest)
  expect_identical(v[["jumble_version"]], as.character(utils::packageVersion("JumbleCNV")))
  expect_identical(v[["count_source"]], "fragment_midpoint_inward")
  expect_identical(v[["input_file"]], "test_sample_1.counts.RDS")
  expect_identical(v[["reference_file"]], "reference.RDS")
  expect_identical(v[["snp_vcf"]], "test_sample_1.vcf.gz")
  expect_identical(v[["design"]], "targeted"); expect_identical(v[["segmentation_alpha"]], "0.01")
  expect_identical(v[["reference_md5"]], unname(tools::md5sum(file.path(r$td, "reference.RDS"))))
  expect_identical(v[["reference_bin_definition_md5"]], v[["counts_bin_definition_md5"]])
  expect_false(any(grepl("/", m$value, fixed = TRUE) & m$item != "run_time"), info = "no path in the manifest")
  expect_identical(r$res$manifest$value, m$value[seq_len(nrow(m))])
})
