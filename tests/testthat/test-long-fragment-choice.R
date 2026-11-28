library(testthat)
library(JumbleCNV)

# The depth signal can be the count of fragments of up to 300 bp (docs/METHODS.md 2.2). The choice is stored in the
# reference by build_reference() and followed by run_jumble() unless the argument is given.

lf_fixture <- function() {
  td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
  if (td == "") td <- "inst/testdata/gene_panel"
  list(td = td, counts = file.path(td, "samples", "test_sample_2.counts.RDS"),
       reference = readRDS(file.path(td, "reference.RDS")))
}

lf_run <- function(reference, counts, ...) {
  out <- tempfile(); dir.create(out)
  reference_file <- tempfile(fileext = ".RDS")
  saveRDS(reference, reference_file)
  set.seed(20261007)
  res <- suppressMessages(run_jumble(counts, reference_file, output_dir = out, snp_vcf = NULL, annotation_mode = "none", ...))
  list(count = data.table::as.data.table(res$targets)$count,
       applied = res$manifest[item == "exclude_long_fragments"]$value)
}

without_medium <- function(path) {
  counts <- readRDS(path)
  counts$count_medium <- NULL
  out <- file.path(tempfile(), basename(path)); dir.create(dirname(out))
  saveRDS(counts, out)
  out
}

test_that("run_jumble follows the reference's choice, and the argument overrides it", {
  fx <- lf_fixture()
  marked <- fx$reference; marked$exclude_long_fragments <- TRUE
  all_fragments <- lf_run(fx$reference, fx$counts)
  asked <- lf_run(fx$reference, fx$counts, exclude_long_fragments = TRUE)
  followed <- lf_run(marked, fx$counts)
  overridden <- lf_run(marked, fx$counts, exclude_long_fragments = FALSE)

  expect_identical(all_fragments$applied, "FALSE")
  expect_identical(asked$applied, "TRUE")
  expect_identical(followed$applied, "TRUE")
  expect_identical(overridden$applied, "FALSE")
  expect_false(identical(asked$count, all_fragments$count))
  expect_identical(followed$count, asked$count)
  expect_identical(overridden$count, all_fragments$count)
})

test_that("a run stops when the count of fragments of up to 300 bp is asked for and missing", {
  fx <- lf_fixture()
  marked <- fx$reference; marked$exclude_long_fragments <- TRUE
  expect_error(lf_run(marked, without_medium(fx$counts)), "1 of 1 query counts hold no count")
  short <- marked; short$allcounts[[1]]$count_medium <- NULL
  expect_error(lf_run(short, fx$counts), "1 of [0-9]+ reference samples hold no count")
  expect_identical(lf_run(fx$reference, without_medium(fx$counts))$applied, "FALSE")
})

test_that("build_reference stores the choice and needs the count in every file", {
  fx <- lf_fixture()
  files <- list.files(file.path(fx$td, "reference"), pattern = "[.]counts[.]RDS$", full.names = TRUE)[1:2]
  annotation_file <- tempfile(fileext = ".RDS")
  saveRDS(list(allgenes = data.table::data.table(), allexons = data.table::data.table()), annotation_file)
  expect_error(build_reference(c(files[1], without_medium(files[2])), annotation_source = annotation_file, genome = "hg19",
                               output_file = tempfile(fileext = ".RDS"), exclude_long_fragments = TRUE),
               "1 of 2 reference count files hold no count")
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg19")
  build <- function(...) suppressMessages(build_reference(files, annotation_source = annotation_file, genome = "hg19",
                                                          output_file = tempfile(fileext = ".RDS"), ...))
  expect_true(build(exclude_long_fragments = TRUE)$exclude_long_fragments)
  expect_false(build()$exclude_long_fragments)
})
