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
             seg = "test_sample_1.seg", jumble_snps.csv = "test_sample_1.jumble_snps.csv",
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

# A gene table from hand-built target bins (200 bp, chromosome 1), segments and annotated genes
gene_table_from <- function(bins, segments, genes) {
  tg <- data.table::data.table(chromosome = "1", start = bins$start, end = bins$start + 199, is_target = TRUE,
                               segment = bins$segment, type = bins$type, count = 100L, gc = 0.5, band = "",
                               long_median = 0, local_snp_bg = NA_real_)
  tg[, log2 := segments$mean[segment]]
  seg <- data.table::data.table(chromosome = "1", start_pos = segments$start_pos, end_pos = segments$end_pos,
                                mean = segments$mean, genes = "", relevance = "")
  allgenes <- data.table::data.table(`Gene stable ID` = paste0("ENSG", seq_len(nrow(genes))), `Gene name` = genes$name,
                                     `Chromosome/scaffold name` = "1", `Gene start (bp)` = genes$start,
                                     `Gene end (bp)` = genes$end, gene_biotype = "protein_coding")
  out <- tempfile(); dir.create(out)
  JumbleCNV:::export_analysis_files(tg, seg, out, "s", list(allgenes = allgenes), NULL)
  data.table::fread(file.path(out, "s.genes.csv"))
}

test_that("two annotated genes with the same name are two rows, each with its own coordinates and bins", {
  g <- gene_table_from(
    data.table::data.table(start = c(1e6, 1e6 + 200, 3e6, 3e6 + 200), segment = c(1L, 1L, 2L, 2L), type = "exonic"),
    data.table::data.table(start_pos = c(1e6, 3e6), end_pos = c(1e6 + 399, 3e6 + 399), mean = c(0, 1)),
    data.table::data.table(name = "DUP", start = c(1e6, 3e6), end = c(1e6 + 399, 3e6 + 399)))
  expect_identical(g$gene, c("DUP", "DUP"))
  expect_equal(g$start, c(1e6, 3e6))
  expect_equal(g$n_bins, c(2, 2))
  expect_equal(g$segmented_median, c(1, 2))
})

test_that("a gene's segments and segment values come only from bins assigned to a segment", {
  g <- gene_table_from(
    data.table::data.table(start = c(1e6, 1e6 + 200, 1e6 + 400, 9e6, 20e6, 20e6 + 200, 21e6),
                           segment = c(1L, 1L, NA, NA, 3L, 3L, NA),
                           type = c("exonic", "exonic", "exonic", "exonic", "tiled", "tiled", "exonic")),
    data.table::data.table(start_pos = c(1e6, 3e6, 20e6), end_pos = c(1e6 + 399, 3e6 + 199, 20e6 + 399),
                           mean = c(0, 1, -1)),
    data.table::data.table(name = c("PARTIAL", "INGAP", "EXONGONE"), start = c(1e6, 9e6, 20e6),
                           end = c(1e6 + 599, 9e6 + 199, 21e6 + 199)))
  data.table::setkey(g, gene)
  expect_identical(g["PARTIAL"]$segments, 1L)                     # the bin outside the segment is not a segment
  expect_identical(g["INGAP"]$segments, 0L)
  expect_true(is.na(g["INGAP"]$segmented_median))                 # no value from a segment 6 Mb away
  expect_equal(g["EXONGONE"]$segmented_median, 0.5)               # its exonic bin has no segment: the segmented bins
})

test_that("a bin next to a breakpoint takes the value of its own segment", {
  g <- gene_table_from(
    data.table::data.table(start = 2e6 + 200 * (0:3), segment = c(1L, 1L, 2L, 2L), type = "exonic"),
    data.table::data.table(start_pos = c(2e6, 2e6 + 400), end_pos = c(2e6 + 399, 2e6 + 799), mean = c(0, 1)),
    data.table::data.table(name = c("AFTER", "ACROSS"), start = c(2e6 + 400, 2e6), end = c(2e6 + 799, 2e6 + 799)))
  data.table::setkey(g, gene)
  expect_identical(g["AFTER"]$segments, 1L)
  expect_equal(c(g["AFTER"]$segmented_min, g["AFTER"]$segmented_max), c(2, 2))
  expect_equal(c(g["ACROSS"]$segments, g["ACROSS"]$segmented_median), c(2, 1.5))
})
