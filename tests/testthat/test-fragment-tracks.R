library(testthat)
library(JumbleCNV)

# The short-fragment track and the fragment-length window are research options, off by default (docs/METHODS.md 2.2):
# by default no short-fragment value is normalised, the bin file carries no short-fragment column, and the main
# signal does not depend on it.

fixture_dir <- function() {
  d <- system.file("testdata", "gene_panel", package = "JumbleCNV")
  if (d == "") d <- "inst/testdata/gene_panel"
  d
}

run_fixture <- function(...) {
  td <- fixture_dir()
  out <- tempfile(); dir.create(out)
  set.seed(20261007)
  res <- suppressMessages(run_jumble(file.path(td, "samples", "test_sample_2.counts.RDS"), file.path(td, "reference.RDS"),
                                     output_dir = out, annotation_mode = "none", ...))
  list(targets = data.table::fread(file.path(out, "test_sample_2.jumble.csv")), manifest = res$manifest)
}

test_that("the short-fragment track is off by default, written only when on, and does not touch the main signal", {
  off <- run_fixture()
  on <- run_fixture(short_fragment_track = TRUE)
  short <- c("count_short", "refmedian_short", "rawLR_short", "log2_short")
  expect_false(any(short %in% names(off$targets)))          # written only with the track on
  expect_true(all(short %in% names(on$targets)))
  expect_gt(sum(on$targets$count_short, na.rm = TRUE), 0)
  expect_gt(mean(is.finite(on$targets$log2_short)), 0.9)
  expect_equal(off$targets$log2, on$targets$log2)
  expect_equal(off$targets$segment, on$targets$segment)
  expect_identical(off$manifest[item == "short_fragment_track"]$value, "FALSE")
  expect_identical(on$manifest[item == "short_fragment_track"]$value, "TRUE")
  expect_identical(off$manifest[item == "exclude_long_fragments"]$value, "FALSE")
  expect_false(formals(run_jumble)$short_fragment_track)
  expect_null(formals(run_jumble)$exclude_long_fragments)
})
