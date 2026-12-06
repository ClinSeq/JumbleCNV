test_that("Full pipeline runs on test data", {
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg19")
  # Paths
  bam_file <- system.file("extdata", "test_sample.bam", package = "JumbleCNV")
  # If not installed yet, use local path
  if (bam_file == "") bam_file <- "../../inst/extdata/test_sample.bam"

  expect_true(file.exists(bam_file))

  # Output dir
  out_dir <- tempdir()

  # 1. Generate Counts
  # WGS mode: the pipeline mechanics need no target BED

  counts <- generate_counts(bam_file, target_bed = NULL, wgs_bin_size = 10000)

  expect_type(counts, "list")
  expect_true("count" %in% names(counts))
  expect_true("ranges" %in% names(counts))

  # Save counts for reference-building mechanics. The generated WGS count object
  # is intentionally not used for the run_jumble() smoke test because a
  # single-sample self-reference is numerically unstable for PCA normalization.
  count_file <- file.path(out_dir, "test_sample.counts.RDS")
  saveRDS(counts, count_file)

  # 2. Build a small WGS reference with local empty annotation so this formal
  # package test remains deterministic and offline-safe.
  genome <- detect_genome(bam_file)
  if (is.null(genome)) genome <- "hg19"

  wgs_ref_file <- file.path(out_dir, "wgs_reference.RDS")
  annotation_file <- file.path(out_dir, "empty_annotation.RDS")
  saveRDS(
    list(
      allgenes = data.table::data.table(),
      allexons = data.table::data.table(),
      cancergenes_clinseq = data.table::data.table()
    ),
    annotation_file
  )

  wgs_reference <- build_reference(
    count_files = c(count_file),
    annotation_source = annotation_file,
    genome = genome,
    output_file = wgs_ref_file
  )

  expect_true(file.exists(wgs_ref_file))
  expect_true("target_template" %in% names(wgs_reference))
  expect_equal(wgs_reference$target_bed_file, "wgs")

  # 3. Run Jumble using stable bundled gene-panel fixtures. This keeps the
  # end-to-end run_jumble() smoke test independent of the synthetic WGS
  # self-reference above.
  testdata_dir <- system.file("testdata", package = "JumbleCNV")
  if (testdata_dir == "") testdata_dir <- "inst/testdata"
  sample_file <- file.path(testdata_dir, "gene_panel/samples/test_sample_1.counts.RDS")
  ref_file <- file.path(testdata_dir, "gene_panel/reference.RDS")

  res <- run_jumble(
    sample_file,
    ref_file,
    output_dir = out_dir,
    annotation_mode = "none"
  )

  expect_type(res, "list")
  expect_true("targets" %in% names(res))
  expect_true("segments" %in% names(res))

  # Check output files
  sample_name <- sub("\\.counts\\.RDS$", "", basename(sample_file), ignore.case = TRUE)
  expect_true(file.exists(file.path(out_dir, paste0(sample_name, ".jumble.csv"))))
  expect_true(file.exists(file.path(out_dir, paste0(sample_name, ".png"))))
})

test_that("a whole-genome query is normalized against a whole-genome reference and segmented at the whole-genome alpha", {
  skip_on_cran()
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg19")
  # Six simulated normals and a query on 500 kb bins of hg19 chromosomes 1 and 2. A bin's expected count is its
  # fraction of non-N bases times a GC curve and a lognormal efficiency shared by all samples, times a library size
  # per normal; the query carries a single-copy loss over 2:50-110 Mb.
  hs <- BSgenome.Hsapiens.UCSC.hg19::Hsapiens
  len <- GenomeInfoDb::seqlengths(hs)[c("chr1", "chr2")]
  names(len) <- c("1", "2")
  bins <- JumbleCNV:::create_wgs_bins(len, 5e5)
  ucsc <- bins
  GenomeInfoDb::seqlevelsStyle(ucsc) <- "UCSC"
  fr <- Biostrings::letterFrequency(Biostrings::getSeq(hs, ucsc), c("GC", "N"), as.prob = TRUE)
  acgt <- 1 - fr[, "N"]
  gc <- ifelse(acgt > 0, fr[, "G|C"] / pmax(acgt, 1e-9), 0.4)
  set.seed(12)
  base <- 2000 * acgt * exp(-6 * (gc - 0.42)^2) * exp(stats::rnorm(length(bins), 0, 0.2))
  lost <- as.character(GenomicRanges::seqnames(bins)) == "2" & GenomicRanges::start(bins) > 50e6 &
    GenomicRanges::end(bins) <= 110e6
  dir <- tempfile("wgs_")
  dir.create(dir)
  write_counts <- function(mu, name) {
    count <- stats::rpois(length(mu), mu)
    medium <- stats::rbinom(length(count), count, 0.7)
    f <- file.path(dir, paste0(name, ".counts.RDS"))
    saveRDS(list(input_bam_file = paste0(name, ".bam"), date_count = "2026-01-01", ranges = bins, chromlength = len,
                 genome = "hg19", count = count, count_short = stats::rbinom(length(count), medium, 0.5),
                 count_medium = medium, count_source = "fragment_midpoint_inward",
                 counts_schema_version = JumbleCNV:::COUNTS_SCHEMA_VERSION), f)
    f
  }
  normals <- vapply(1:6, function(j) write_counts(base * stats::runif(1, 0.7, 1.3), paste0("n", j)), character(1))
  query <- write_counts(base * ifelse(lost, 0.5, 1), "query")
  annotation <- file.path(dir, "annotation.RDS")
  saveRDS(list(allgenes = data.table::data.table(), allexons = data.table::data.table()), annotation)
  ref_file <- file.path(dir, "reference.RDS")
  suppressMessages(build_reference(normals, annotation_source = annotation, genome = "hg19", output_file = ref_file))

  segment <- JumbleCNV:::segment_data
  used_alpha <- NULL
  local_mocked_bindings(segment_data = function(targets, alpha = NULL, ...) {
    used_alpha <<- alpha
    segment(targets, alpha = alpha, ...)
  })
  out <- file.path(dir, "out")
  dir.create(out)
  suppressMessages(suppressWarnings(run_jumble(query, ref_file, output_dir = out, annotation_mode = "none")))
  expect_identical(used_alpha, 1e-5)
  manifest <- data.table::fread(file.path(out, "query.manifest.tsv"))
  expect_identical(manifest[item %in% c("design", "segmentation_alpha")]$value, c("wgs", "1e-05"))

  b <- data.table::fread(file.path(out, "query.jumble.csv"))
  in_loss <- b$chromosome == 2 & b$start > 50e6 & b$end <= 110e6
  expect_lt(abs(stats::median(b$log2[in_loss], na.rm = TRUE) - stats::median(b$log2[!in_loss], na.rm = TRUE) + 1), 0.1)
  seg <- data.table::fread(file.path(out, "query.seg"))
  lost_seg <- seg[seg.mean < -0.5]
  expect_identical(lost_seg$chrom, 2L)
  expect_lte(max(abs(c(lost_seg$loc.start, lost_seg$loc.end) - c(50e6, 110e6))), 5e5)
  expect_lt(abs(lost_seg$seg.mean + 1), 0.1)
  cv <- data.table::fread(file.path(out, "query.cn_variability.csv"))
  expect_identical(cv$n_arms, 4L)
  expect_gt(cv$var_loss, cv$var_gain)
})

test_that("generate_counts works with targeted mode (BED file)", {
  bam_file <- system.file("extdata", "test_sample.bam", package = "JumbleCNV")
  if (bam_file == "") bam_file <- "../../inst/extdata/test_sample.bam"
  
  expect_true(file.exists(bam_file))
  
  # Create a mock BED file
  mock_bed_path <- tempfile(fileext = ".bed")
  bed_content <- data.frame(
    chromosome = c("1", "2"),
    start = c(10000, 50000),
    end = c(20000, 60000)
  )
  write.table(bed_content, mock_bed_path, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
  
  # Ensure the mock bed file exists
  expect_true(file.exists(mock_bed_path))
  
  # Test generate_counts in targeted mode
  counts <- generate_counts(bam_file, target_bed = mock_bed_path)
  
  expect_type(counts, "list")
  expect_true("count" %in% names(counts))
  expect_true("ranges" %in% names(counts))
  expect_true("bed" %in% names(counts))
  expect_false(is.null(counts$bed))
})
