library(testthat)
library(JumbleCNV)

# SNP and somatic VCF input: which records count as evidence, which column is the tumour's, and which variants a
# hotspot list names.

vi_vcf <- function(sample_names, rows, header_extra = character(0)) {
  f <- tempfile(fileext = ".vcf")
  writeLines(c("##fileformat=VCFv4.2", "##contig=<ID=1,length=249250621>",
               '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
               '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
               header_extra,
               paste0("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t", paste(sample_names, collapse = "\t")),
               rows), f)
  f
}

vi_targets <- data.table::data.table(chromosome = "1", start = c(1000L, 2000L, 3000L), end = c(1199L, 2199L, 3199L),
                                     bin = 1:3, is_target = TRUE)

test_that("only single-base substitutions are SNP evidence", {
  f <- vi_vcf("TUM", c("1\t1010\t.\tA\tG\t.\tPASS\t.\tGT:AD\t0/1:50,50",
                       "1\t2010\t.\tA\tAT\t.\tPASS\t.\tGT:AD\t0/1:50,50",
                       "1\t3010\t.\tCA\tC\t.\tPASS\t.\tGT:AD\t0/1:50,50"))
  s <- suppressMessages(process_snps(f, vi_targets, sample_name = "TUM"))
  expect_identical(s$start, 1010L)
  expect_identical(s$type, "A>G")
})

test_that("a genotyped normal without allele depths gives tumour-normal mode", {
  s <- data.table::data.table(allele_ratio = c(0.5, 0.97), DP = c(100L, 100L), AD = c(50L, 97L), RD = c(50L, 3L),
                              normal_AD = NA_integer_, normal_RD = NA_integer_, normal_GT = c("0/1", "1/1"))
  cl <- classify_snp_sites(s)
  expect_identical(attr(cl, "snp_mode"), "tumour_normal")
  expect_identical(cl$site_class, c("het", "hom_alt"))
  s$normal_GT <- NA_character_
  expect_identical(attr(classify_snp_sites(s), "snp_mode"), "tumour_only")
})

test_that("a missing SNP VCF stops the run instead of running on depth alone", {
  td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
  if (td == "") td <- "inst/testdata/gene_panel"
  expect_error(suppressMessages(run_jumble(file.path(td, "samples", "test_sample_2.counts.RDS"), file.path(td, "reference.RDS"),
                                           output_dir = tempfile(), snp_vcf = file.path(tempdir(), "no_such.vcf.gz"),
                                           annotation_mode = "none")),
               "SNP VCF not found")
})

test_that("the somatic tumour column follows the tumor_sample header, a TUMOR column, a single column or the name", {
  rows <- "1\t1010\t.\tA\tG\t.\tPASS\t.\tGT:AD\t0/1:90,10\t0/1:60,40"
  col_of <- function(f, name = NULL) {
    JumbleCNV:::somatic_tumour_column(VariantAnnotation::readVcf(f), name, JumbleCNV:::vcf_header_value(f, "tumor_sample"))
  }
  expect_identical(col_of(vi_vcf(c("T1", "N1"), rows, "##tumor_sample=T1")), 1L)
  expect_identical(col_of(vi_vcf(c("N1", "T1"), rows, "##tumor_sample=T1")), 2L)
  expect_identical(col_of(vi_vcf(c("TUMOR", "NORMAL"), rows)), 1L)
  expect_identical(col_of(vi_vcf("only", "1\t1010\t.\tA\tG\t.\tPASS\t.\tGT:AD\t0/1:60,40")), 1L)
  expect_identical(unname(col_of(vi_vcf(c("P1-N", "P1-T"), rows), "P1-T")), 2L)
  expect_error(col_of(vi_vcf(c("P1-N", "P1-T"), rows), "P1"), "2 columns match")
  expect_error(col_of(vi_vcf(c("A", "B"), rows), "P1"), "cannot be chosen")
})

test_that("somatic records with more than one alternative allele are not used", {
  f <- vi_vcf("TUMOR", c("1\t1010\t.\tA\tG\t.\tPASS\t.\tGT:AD\t0/1:60,40",
                         "1\t2010\t.\tA\tG,T\t.\tPASS\t.\tGT:AD\t1/2:20,40,40"))
  ref <- list(ranges = GenomicRanges::GRanges("1", IRanges::IRanges(c(1, 2001), c(2000, 4000))))
  so <- suppressMessages(JumbleCNV:::process_somatic_vcf(f, ref))
  expect_identical(so$start, 1010L)
})

test_that("a hotspot row with a transcript needs the variant on that transcript; any listed variant is a hotspot", {
  hl <- JumbleCNV:::read_hotspot_list(data.frame(symbol = c("GENEC", NA), protein_start = c("7", NA),
                                                 consequence = c("missense", NA), transcript = c("ENST09", NA),
                                                 chromosome = c(NA, "5"), start = c(NA, "1000"), ref = c(NA, "G"), alt = c(NA, "A")))
  dt <- data.table::data.table(chromosome = c("1", "1", "1", "5"), start = c(14, 14, 14, 1000), REF = c("T", "T", "T", "G"),
                               ALT = c("A", "A", "A", "A"), SYMBOL = c("GENEC", "GENEC", "GENEC", NA),
                               Consequence = c("missense_variant", "missense_variant", "missense_variant", NA),
                               Protein_position = c("7/90", "7/90", "7/90", NA), Feature = c("ENST09.3", "", NA, NA),
                               CANONICAL = NA_character_, IMPACT = NA_character_, CLIN_SIG = NA_character_)
  expect_identical(JumbleCNV:::match_hotspots(dt, hl), c(TRUE, FALSE, FALSE, TRUE))
  eff <- JumbleCNV:::annotate_hotspots(data.table::copy(dt), hl)
  expect_identical(eff$effect, c("hotspot", NA, NA, "hotspot"))
})
