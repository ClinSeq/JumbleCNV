library(testthat)
library(JumbleCNV)

# SNP site classes and the two input modes: classes from the matched normal when present,
# else from the tumour; population frequencies read from Mutect2's POPAF or VEP's CSQ.

write_vcf <- function(path, header_extra, sample_names, rows) {
  lines <- c("##fileformat=VCFv4.2",
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
             '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
             '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
             header_extra,
             paste0("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t", paste(sample_names, collapse = "\t")),
             rows)
  writeLines(lines, path)
  path
}

test_that("classification follows the normal's genotype in tumour-normal mode and the tumour ratio otherwise", {
  s <- data.table::data.table(allele_ratio = c(0.5, 0.95, 0.3, 0.98, 0.1, 0.5, 29 / 30),
                              DP = c(100L, 100L, 100L, 100L, 15L, 2L, 30L),
                              AD = c(50L, 95L, 30L, 98L, 2L, 1L, 29L), RD = c(50L, 5L, 70L, 2L, 13L, 1L, 1L),
                              normal_AD = c(50L, 60L, 30L, 60L, 55L, 40L, 40L), normal_RD = c(50L, 0L, 30L, 0L, 50L, 40L, 40L),
                              normal_GT = c("0/1", "1/1", "0|1", NA, "0/1", "0/1", "0/1"))
  tn <- classify_snp_sites(s)
  expect_identical(attr(tn, "snp_mode"), "tumour_normal")
  # the normal decides at 3 or more tumour reads: two reads are too few, and one read of the lost allele under a
  # loss of heterozygosity still leaves the site heterozygous
  expect_identical(tn$site_class, c("het", "hom_alt", "het", "hom_alt", "het", "other", "het"))
  to <- classify_snp_sites(s[, .(allele_ratio, DP, AD, RD)])
  expect_identical(attr(to, "snp_mode"), "tumour_only")
  expect_identical(attr(to, "snp_input"), "unfiltered")              # one deep site in five lies within 0.02 of 1
  # 0.95 is five reads of the other allele: heterozygous; two reads or one of an allele are too few
  expect_identical(to$site_class, c("het", "het", "het", "hom_alt", "other", "other", "other"))
  expect_error(classify_snp_sites(s[, .(allele_ratio, DP, AD, RD)], mode = "tumour_normal"), "needs normal")
  forced <- classify_snp_sites(s, mode = "tumour_only")
  expect_identical(attr(forced, "snp_mode"), "tumour_only")
})

test_that("process_snps carries the normal's column and reads POPAF and CSQ frequencies", {
  targets <- data.table::data.table(chromosome = "1", start = c(1000L, 2000L, 3000L, 4000L), end = c(1199L, 2199L, 3199L, 4199L),
                                    bin = 1:4, is_target = TRUE)
  # Mutect2-style: one tumour column, POPAF as negative log10
  f1 <- tempfile(fileext = ".vcf")
  write_vcf(f1, '##INFO=<ID=POPAF,Number=A,Type=Float,Description="negative log 10 population allele frequency">', "TUM",
            c("1\t1010\t.\tA\tG\t.\tPASS\tPOPAF=1.0\tGT:AD:DP\t0/1:40,60:100",
              "1\t2010\t.\tC\tT\t.\tPASS\tPOPAF=0.301\tGT:AD:DP\t1/1:1,99:100",
              "1\t3010\t.\tG\tA\t.\tPASS\t.\tGT:AD:DP\t0/1:50,50:100"))
  t1 <- suppressMessages(process_snps(f1, targets, sample_name = "TUM"))
  expect_equal(t1$population_af, c(0.1, 10^-0.301, NA_real_), tolerance = 1e-6)
  expect_false("normal_AD" %in% names(t1))
  # tumour and normal columns, VEP CSQ with MAX_AF
  f2 <- tempfile(fileext = ".vcf")
  write_vcf(f2, '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. Format: Allele|Consequence|SYMBOL|MAX_AF">',
            c("NORMAL", "TUM"),
            c("1\t1010\t.\tA\tG\t.\tPASS\tCSQ=G|intron_variant|GENE1|0.25\tGT:AD:DP\t0/1:48,52:100\t0/1:70,30:100",
              "1\t2010\t.\tC\tT\t.\tPASS\tCSQ=T|intron_variant|GENE1|0.6\tGT:AD:DP\t1/1:0,80:80\t1/1:3,97:100",
              "1\t3010\t.\tG\tA\t.\tPASS\tCSQ=A|intron_variant|GENE2|\tGT:AD:DP\t0/1:50,50:100\t0/1:50,50:100"))
  t2 <- suppressMessages(process_snps(f2, targets, sample_name = "TUM", normal_sample = "NORMAL"))
  expect_identical(t2$sample[1], "TUM")
  expect_identical(t2$normal_GT, c("0/1", "1/1", "0/1"))
  expect_identical(t2$normal_AD, c(52L, 80L, 50L))
  expect_identical(t2$AD, c(30L, 97L, 50L))
  expect_equal(t2$population_af, c(0.25, 0.6, NA_real_))
  cl <- classify_snp_sites(t2)
  expect_identical(attr(cl, "snp_mode"), "tumour_normal")
  expect_identical(cl$site_class, c("het", "hom_alt", "het"))
  expect_error(suppressMessages(process_snps(f2, targets, sample_name = "TUM", normal_sample = "NOSUCH")), "not a column")
})

test_that("the tumour column is chosen by elimination against the normal or explicitly, and recorded; otherwise the run stops", {
  targets <- data.table::data.table(chromosome = "1", start = c(1000L, 2000L), end = c(1199L, 2199L), bin = 1:2, is_target = TRUE)
  # normal first, names unrelated to the input's name
  f <- tempfile(fileext = ".vcf")
  write_vcf(f, character(0), c("PAIR-N-1", "PAIR-T-1"),
            c("1\t1010\t.\tA\tG\t.\tPASS\t.\tGT:AD:DP\t0/1:50,50:100\t0/1:70,30:100",
              "1\t2010\t.\tC\tT\t.\tPASS\t.\tGT:AD:DP\t0/1:48,52:100\t0/1:20,80:100"))
  by_normal <- suppressMessages(process_snps(f, targets, sample_name = "unrelated", normal_sample = "PAIR-N-1"))
  expect_identical(attr(by_normal, "vcf_sample"), "PAIR-T-1")
  expect_identical(by_normal$AD, c(30L, 80L))
  explicit <- suppressMessages(process_snps(f, targets, sample_name = "unrelated", vcf_sample = "PAIR-T-1"))
  expect_identical(attr(explicit, "vcf_sample"), "PAIR-T-1")
  expect_identical(explicit$AD, c(30L, 80L))
  # no column matches the input's name, or both do: the normal's allele depths are never taken for the tumour's
  expect_error(suppressMessages(process_snps(f, targets, sample_name = "unrelated")), "no column matches.*vcf_sample")
  expect_error(suppressMessages(process_snps(f, targets, sample_name = "PAIR")), "2 columns match.*vcf_sample")
  expect_identical(attr(suppressMessages(process_snps(f, targets, sample_name = "PAIR-T")), "vcf_sample"), "PAIR-T-1")
  expect_error(suppressMessages(process_snps(f, targets, vcf_sample = "NOSUCH")), "not a column")
  # a bgzipped file named .vcf.bgz is read
  bgz <- Rsamtools::bgzip(f, dest = paste0(tempfile(), ".vcf.bgz"))
  expect_identical(attr(suppressMessages(process_snps(bgz, targets, vcf_sample = "PAIR-T-1")), "vcf_sample"), "PAIR-T-1")
})

test_that("tumour-only classification is symmetric, data-driven at the edges, and tells filtered from unfiltered input", {
  set.seed(4)
  n <- 2000L
  dp <- rep(200L, n)
  # unfiltered: 40 % homozygous-alternate at the edge (ratio about 0.995), 10 % homozygous-reference, the rest
  # heterozygous, a third of those under a strong imbalance on either side (0.15 and 0.85)
  r <- c(rbinom(800, 200, 0.995) / 200, rbinom(200, 200, 0.005) / 200, rbinom(600, 200, 0.5) / 200,
         rbinom(200, 200, 0.15) / 200, rbinom(200, 200, 0.85) / 200)
  s <- data.table::data.table(allele_ratio = r, DP = dp, AD = round(r * dp), RD = dp - round(r * dp))
  cl <- classify_snp_sites(s)
  expect_identical(attr(cl, "snp_input"), "unfiltered")
  band <- attr(cl, "hom_band")
  expect_true(band >= 0.02 && band <= 0.10)
  expect_identical(cl$site_class[1001:2000], rep("het", 1000))        # both imbalanced sides are heterozygous
  expect_gt(mean(cl$site_class[1:800] == "hom_alt"), 0.98)
  expect_gt(mean(cl$site_class[801:1000] == "other"), 0.98)
  # ratios above 0.75 at a heterozygous site stay heterozygous
  expect_identical(cl$site_class[r > 0.75 & r < 1 - band], rep("het", sum(r > 0.75 & r < 1 - band)))
  # het-filtered input: no homozygous cluster, so every site with 3 or more reads of each allele is heterozygous,
  # including those far out
  h <- data.table::data.table(allele_ratio = c(rbinom(900, 200, 0.5) / 200, rbinom(100, 200, 0.95) / 200), DP = 200L)
  h[, `:=`(AD = round(allele_ratio * DP), RD = DP - round(allele_ratio * DP))]
  ch <- classify_snp_sites(h)
  expect_identical(attr(ch, "snp_input"), "het_filtered")
  expect_true(is.na(attr(ch, "hom_band")))
  enough <- pmin(h$AD, h$RD) >= 3
  expect_gt(sum(enough[901:1000]), 90)
  expect_identical(ch$site_class, ifelse(enough, "het", "other"))
  # a shallow site is heterozygous with 3 or more reads of each allele, and other with fewer
  h[1:10, `:=`(allele_ratio = 0.5, DP = 10L, AD = 5L, RD = 5L)]
  h[11:20, `:=`(allele_ratio = 0.8, DP = 10L, AD = 8L, RD = 2L)]
  ch <- classify_snp_sites(h)
  expect_identical(ch$site_class[1:10], rep("het", 10))
  expect_identical(ch$site_class[11:20], rep("other", 10))
})

test_that("sex is inferred from the heterozygous density on X relative to the autosomes", {
  targets <- data.table::rbindlist(list(
    data.table::data.table(chromosome = "1", start = seq(1e6, by = 1e4, length.out = 400), is_target = TRUE),
    data.table::data.table(chromosome = "X", start = seq(10e6, by = 1e4, length.out = 200), is_target = TRUE)))
  targets[, end := start + 199L]
  snps <- data.table::data.table(chromosome = c(rep("1", 200), rep("X", 100)),
                                 start = c(seq(1e6, by = 2e4, length.out = 200), seq(10e6, by = 2e4, length.out = 100)))
  expect_identical(infer_sex_from_het(rep(TRUE, 300), snps, targets), "female")
  expect_identical(infer_sex_from_het(c(rep(TRUE, 200), rep(FALSE, 100)), snps, targets), "male")
  expect_true(is.na(infer_sex_from_het(c(rep(TRUE, 200), rep(c(TRUE, FALSE, FALSE, FALSE, FALSE), 20)[1:100] & FALSE | c(rep(TRUE, 3), rep(FALSE, 97))), snps, targets)))
  expect_true(is.na(infer_sex_from_het(rep(TRUE, 300), snps, targets[chromosome == "1"])))   # too few X targets
})
