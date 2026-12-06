library(testthat)
library(JumbleCNV)

test_that("Reference building works for gene panel", {
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg19")
  # Use package test data
  testdata_dir <- system.file("testdata", package = "JumbleCNV")
  if (testdata_dir == "") testdata_dir <- "inst/testdata" # For development

  ref_samples <- list.files(
    file.path(testdata_dir, "gene_panel/reference"),
    pattern = "\\.counts\\.RDS$",
    full.names = TRUE
  )

  skip_if(length(ref_samples) == 0, "No reference samples found")

  out_dir <- tempdir()
  ref_file <- file.path(out_dir, "test_gene_panel_ref.RDS")
  annotation_file <- file.path(out_dir, "empty_annotation.RDS")

  saveRDS(
    list(
      allgenes = data.table::data.table(),
      allexons = data.table::data.table(),
      cancergenes_clinseq = data.table::data.table()
    ),
    annotation_file
  )

  reference <- build_reference(
    count_files = ref_samples,
    annotation_source = annotation_file,
    genome = "hg19",
    output_file = ref_file,
    cores = 1
  )

  expect_true(file.exists(ref_file))
  expect_true("target_template" %in% names(reference))
  expect_true("ranges" %in% names(reference))
  expect_true("chromlength" %in% names(reference))
  expect_equal(length(reference$samples), length(ref_samples))
  expect_gt(nrow(reference$target_template), 100)
  expect_equal(nrow(reference$target_template), length(readRDS(ref_samples[1])$ranges)) # one row per bin of the counts
})

test_that("Reference building works for WGS", {
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg19")
  bam_file <- system.file("extdata", "test_sample.bam", package = "JumbleCNV")
  if (bam_file == "") bam_file <- "inst/extdata/test_sample.bam"

  expect_true(file.exists(bam_file))

  out_dir <- tempdir()
  count_file <- file.path(out_dir, "test_sample.wgs.counts.RDS")
  ref_file <- file.path(out_dir, "test_wgs_ref.RDS")
  annotation_file <- file.path(out_dir, "empty_annotation.RDS")

  counts <- generate_counts(
    bam_file = bam_file,
    target_bed = NULL,
    wgs_bin_size = 1000000
  )
  saveRDS(counts, count_file)

  saveRDS(
    list(
      allgenes = data.table::data.table(),
      allexons = data.table::data.table(),
      cancergenes_clinseq = data.table::data.table()
    ),
    annotation_file
  )

  reference <- build_reference(
    count_files = count_file,
    annotation_source = annotation_file,
    genome = "hg19",
    output_file = ref_file,
    cores = 1
  )

  expect_true(file.exists(ref_file))
  expect_true("target_template" %in% names(reference))
  expect_equal(length(reference$samples), 1L)
  expect_gt(nrow(reference$target_template), 100)
  expect_equal(nrow(reference$target_template), length(counts$ranges)) # one row per WGS bin
  expect_equal(reference$target_bed_file, "wgs")
})

test_that("a reference carries the metadata it is given, its annotation and a composition statement", {
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg19")
  testdata_dir <- system.file("testdata", package = "JumbleCNV")
  if (testdata_dir == "") testdata_dir <- "inst/testdata"
  ref_samples <- list.files(file.path(testdata_dir, "gene_panel/reference"), pattern = "\\.counts\\.RDS$", full.names = TRUE)
  skip_if(length(ref_samples) < 2, "No reference samples found")
  annotation_file <- tempfile(fileext = ".RDS")
  saveRDS(list(allgenes = data.table::data.table(), allexons = data.table::data.table(),
               cancergenes_clinseq = data.table::data.table(), annotation_version = "test-annotation 1"), annotation_file)
  names <- sub("\\.counts\\.RDS$", "", basename(ref_samples))
  md <- data.frame(sample = names[1:2], specimen_type = c("blood", "ffpe"), batch = c("b1", "b1"))
  ref <- suppressMessages(build_reference(ref_samples, annotation_source = annotation_file, genome = "hg19",
                                          output_file = tempfile(fileext = ".RDS"), sample_metadata = md))
  expect_identical(names(ref$sample_metadata), c("sample", "specimen_type", "assay", "batch"))
  expect_identical(ref$sample_metadata$sample, names)
  expect_identical(ref$sample_metadata$specimen_type[1:2], c("blood", "ffpe"))
  expect_true(all(is.na(ref$sample_metadata$assay)))
  expect_identical(ref$composition$specimen_types, "blood:1;ffpe:1")
  expect_identical(ref$composition$batches, "b1:2")
  expect_true(is.na(ref$composition$assays))
  expect_identical(ref$composition$n_samples, length(ref_samples))
  expect_identical(ref$composition$annotation, paste(basename(annotation_file), "test-annotation 1"))
  expect_identical(ref$annotation$md5, unname(tools::md5sum(annotation_file)))
  expect_identical(ref$reference_schema_version, "0.7")
  expect_match(ref$built, "^\\d{4}-\\d{2}-\\d{2}T")
  # a sample the count files do not have is an error; no metadata at all is fine and all NA
  expect_error(build_reference(ref_samples, annotation_source = annotation_file, genome = "hg19",
                               output_file = tempfile(fileext = ".RDS"), sample_metadata = data.frame(sample = "nobody")),
               "not among the count files")
  bare <- suppressMessages(build_reference(ref_samples, annotation_source = annotation_file, genome = "hg19",
                                           output_file = tempfile(fileext = ".RDS")))
  expect_true(all(is.na(bare$sample_metadata$specimen_type)))
  expect_true(is.na(bare$composition$specimen_types))
})

test_that("the run manifest states the reference's composition, NA for a reference built without one", {
  td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
  if (td == "") td <- "inst/testdata/gene_panel"
  skip_if(!file.exists(file.path(td, "reference.RDS")), "Fixture not found")
  ref <- readRDS(file.path(td, "reference.RDS"))
  ref$composition <- NULL
  counts <- readRDS(file.path(td, "samples", "test_sample_1.counts.RDS"))
  m <- JumbleCNV:::build_run_manifest("s", "s.counts.RDS", "reference.RDS", ref, counts, NULL, NULL, "optim", FALSE, NULL, "auto")
  v <- setNames(m$value, m$item)
  expect_true(all(is.na(v[c("reference_built", "reference_annotation", "reference_specimen_types", "reference_assays", "reference_batches")])))
  ref$composition <- list(built = "2026-11-02T10:00:00+0100", annotation = "biomart host 113", specimen_types = "blood:5",
                          assays = NA_character_, batches = "b1:3;b2:2")
  v <- with(JumbleCNV:::build_run_manifest("s", "s.counts.RDS", "reference.RDS", ref, counts, NULL, NULL, "optim", FALSE, NULL, "auto"), setNames(value, item))
  expect_identical(unname(v[c("reference_built", "reference_annotation", "reference_specimen_types", "reference_batches")]),
                   c("2026-11-02T10:00:00+0100", "biomart host 113", "blood:5", "b1:3;b2:2"))
  expect_true(is.na(v[["reference_assays"]]))
})

test_that("an unreachable Ensembl stops with a pointer to the offline annotation file", {
  local_mocked_bindings(get_ensembl_mart = function(...) stop("could not resolve host"))
  expect_error(generate_gene_annotation("hg19"), "annotation file as annotation_source")
})
