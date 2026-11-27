# Read counts of somatic variants: taken from the VCF, never filled in.

test_that("a somatic VCF without AD or DP gives missing read counts and keeps its variants", {
  skip_if_not_installed("VariantAnnotation")
  vcf_file <- tempfile(fileext = ".vcf")
  on.exit(unlink(vcf_file))
  writeLines(c("##fileformat=VCFv4.2",
               "##contig=<ID=1,length=249250621>",
               '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
               '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele fraction">',
               "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ttumour",
               "1\t1000\t.\tA\tT\t.\tPASS\t.\tGT:AF\t0/1:0.31",
               "1\t2000\t.\tG\tC\t.\tPASS\t.\tGT:AF\t0/1:0.08"), vcf_file)
  vcf <- VariantAnnotation::readVcf(vcf_file)
  som <- JumbleCNV:::extract_base_variants(vcf, 1L)
  expect_equal(som$AF, c(0.31, 0.08))
  expect_true(all(is.na(som$AO)))
  expect_true(all(is.na(som$DP)))
})

test_that("a somatic VCF with AD gives the counts it reports", {
  skip_if_not_installed("VariantAnnotation")
  vcf_file <- tempfile(fileext = ".vcf")
  on.exit(unlink(vcf_file))
  writeLines(c("##fileformat=VCFv4.2",
               "##contig=<ID=1,length=249250621>",
               '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
               '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
               "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ttumour",
               "1\t1000\t.\tA\tT\t.\tPASS\t.\tGT:AD\t0/1:70,30",
               "1\t2000\t.\tG\tC\t.\tPASS\t.\tGT:AD\t0/1:97,3"), vcf_file)
  som <- JumbleCNV:::extract_base_variants(VariantAnnotation::readVcf(vcf_file), 1L)
  expect_equal(som$AO, c(30, 3))
  expect_equal(som$DP, c(100, 100))
})

somatic_test_vcf <- function(format_lines, format, values) {
  f <- tempfile(fileext = ".vcf")
  writeLines(c("##fileformat=VCFv4.2", "##contig=<ID=1,length=249250621>",
               '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">', format_lines,
               "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ttumour",
               sprintf("1\t%d\t.\tA\tT\t.\tPASS\t.\t%s\t%s", 1000L * seq_along(values), format, values)), f)
  f
}

test_that("a somatic VCF with RO and AO gives the fraction and the counts from them", {
  skip_if_not_installed("VariantAnnotation")
  f <- somatic_test_vcf(c('##FORMAT=<ID=RO,Number=1,Type=Integer,Description="Reference reads">',
                          '##FORMAT=<ID=AO,Number=A,Type=Integer,Description="Alternate reads">'),
                        "GT:RO:AO", c("0/1:60:40", "0/1:95:5"))
  on.exit(unlink(f))
  som <- JumbleCNV:::extract_base_variants(VariantAnnotation::readVcf(f), 1L)
  expect_equal(som$AF, c(0.4, 0.05))
  expect_equal(som$AO, c(40, 5))
  expect_equal(som$DP, c(100, 100))
})

test_that("a somatic VCF with neither a fraction nor read counts is ignored with a warning", {
  skip_if_not_installed("VariantAnnotation")
  f <- somatic_test_vcf(character(0), "GT", c("0/1", "0/1"))
  on.exit(unlink(f))
  expect_null(JumbleCNV:::extract_base_variants(VariantAnnotation::readVcf(f), 1L))
  expect_warning(res <- suppressMessages(JumbleCNV:::process_somatic_vcf(f, reference = NULL)), "no allele fraction")
  expect_null(res)
})

test_that("a record without a value has a missing fraction, not zero", {
  skip_if_not_installed("VariantAnnotation")
  f <- somatic_test_vcf('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">', "GT:AD",
                        c("0/1:70,30", "0/1:.", "0/1:0,0"))
  on.exit(unlink(f))
  som <- JumbleCNV:::extract_base_variants(VariantAnnotation::readVcf(f), 1L)
  expect_equal(som$AF, c(0.3, NA, NA))
  expect_true(isTRUE(attr(som, "counts_reported")))
})
