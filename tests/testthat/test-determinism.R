library(testthat)
library(JumbleCNV)

# The output does not depend on the random-number state, and the sex-chromosome correction takes its
# boundaries from the genome build.

test_that("missing log ratios are imputed as 0, without random draws", {
  d <- data.table::data.table(lr = c(0.2, NA, -0.1, NA))
  set.seed(1); a <- JumbleCNV:::impute_missing_logr(d, "lr")
  set.seed(2); b <- JumbleCNV:::impute_missing_logr(d, "lr")
  expect_identical(a$lr, c(0.2, 0, -0.1, 0))
  expect_identical(a, b)
})

test_that("a run gives the same output whatever the random-number state", {
  td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
  run <- function(seed) {
    od <- tempfile("det_"); dir.create(od); on.exit(unlink(od, recursive = TRUE))
    set.seed(seed)
    suppressWarnings(suppressMessages(run_jumble(file.path(td, "samples", "test_sample_2.counts.RDS"),
                                                 file.path(td, "reference.RDS"), output_dir = od,
                                                 annotation_mode = "none")))
    data.table::fread(list.files(od, pattern = "[.]jumble[.]csv$", full.names = TRUE)[1])
  }
  a <- run(1); b <- run(987654)
  expect_identical(a$log2, b$log2)
  expect_identical(a$segment, b$segment)
})

test_that("pseudoautosomal and chrY heterochromatin boundaries follow the genome build", {
  expect_identical(JumbleCNV:::sex_chromosome_bounds("hg19"),
                   c(par1_end = 2699520, par2_start = 154931044, yq12_start = 28800000))
  expect_identical(JumbleCNV:::sex_chromosome_bounds("hg38"),
                   c(par1_end = 2781479, par2_start = 155701383, yq12_start = 26600000))
  expect_identical(JumbleCNV:::sex_chromosome_bounds(NULL), JumbleCNV:::sex_chromosome_bounds("hg19"))
  expect_error(JumbleCNV:::sex_chromosome_bounds("hg18"), "unsupported genome")
  # chrX at 2.75 Mb lies in PAR1 on hg38 but not on hg19; chrX at 155.0 Mb lies in PAR2 on hg19 but not on hg38;
  # chrY ending at 27.0 Mb is euchromatic on hg19 and in Yq12 on hg38
  t <- data.table::data.table(chromosome = c("X", "X", "X", "Y"), start = c(2740001, 50000001, 154990001, 26990001),
                              end = c(2750000, 50010000, 155000000, 27000000), lr = 0,
                              male_from_x = TRUE, male_from_y = TRUE)
  h19 <- JumbleCNV:::correct_sex_chromosomes(t, "lr", genome = "hg19")
  h38 <- JumbleCNV:::correct_sex_chromosomes(t, "lr", genome = "hg38")
  expect_identical(h19$lr, c(1, 1, 0, 1))
  expect_identical(h38$lr, c(0, 1, 1, 0))
})

test_that("run_jumble(prefix = ) names the output files", {
  td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
  od <- tempfile("prefix_"); dir.create(od); on.exit(unlink(od, recursive = TRUE))
  suppressWarnings(suppressMessages(run_jumble(file.path(td, "samples", "test_sample_2.counts.RDS"),
                                               file.path(td, "reference.RDS"), output_dir = od,
                                               annotation_mode = "none", prefix = "my_prefix")))
  f <- list.files(od)
  expect_true("my_prefix.jumble.csv" %in% f)
  expect_true("my_prefix.png" %in% f)
  expect_false(any(grepl("test_sample_2", f)))
})

test_that("jumble-run.R runs end to end with --prefix and reports --version (installed package only)", {
  # Runs under R CMD check, where the script and the package are installed together
  skip_if(!nzchar(Sys.getenv("_R_CHECK_PACKAGE_NAME_")), "installed-package test (R CMD check only)")
  skip_if_not_installed("optparse")
  script <- system.file("scripts", "jumble-run.R", package = "JumbleCNV")
  td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
  rscript <- file.path(R.home("bin"), "Rscript")
  v <- system2(rscript, c(shQuote(script), "--version"), stdout = TRUE, stderr = FALSE)
  expect_true(any(grepl(paste0("^JumbleCNV ", as.character(utils::packageVersion("JumbleCNV")), "$"), v)))
  od <- tempfile("cli_"); on.exit(unlink(od, recursive = TRUE))
  dir.create(od)
  hot <- file.path(od, "hotspots.tsv")
  data.table::fwrite(data.table::data.table(chromosome = "1", start = 1000), hot, sep = "\t")
  status <- system2(rscript, c(shQuote(script), "-r", shQuote(file.path(td, "reference.RDS")),
                               "-b", shQuote(file.path(td, "samples", "test_sample_2.counts.RDS")),
                               "-o", shQuote(od), "-p", "cli_check", "--hotspot-list", shQuote(hot)), stdout = FALSE, stderr = FALSE)
  expect_identical(status, 0L)
  expect_true(file.exists(file.path(od, "cli_check.jumble.csv")))
  m <- data.table::fread(file.path(od, "cli_check.manifest.tsv"))
  expect_identical(m[item == "hotspot_list"]$value, "hotspots.tsv")
})
