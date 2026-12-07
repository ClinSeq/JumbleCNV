library(testthat)
library(JumbleCNV)

# Inputs that would give wrong results are refused or repaired consistently: count files, genome builds, the
# reference's size, coverage, the X panel correction and target BED files.

ic_bins <- function(chrom = "1", n = 4) {
  GenomicRanges::GRanges(chrom, IRanges::IRanges(seq(1, by = 1000, length.out = n), width = 200))
}

ic_fixture <- function() {
  td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
  if (td == "") td <- "inst/testdata/gene_panel"
  list(td = td, counts = file.path(td, "samples", "test_sample_2.counts.RDS"),
       reference = readRDS(file.path(td, "reference.RDS")),
       normals = list.files(file.path(td, "reference"), pattern = "[.]counts[.]RDS$", full.names = TRUE))
}

ic_save <- function(x, name = "s.counts.RDS") {
  out <- file.path(tempfile(), name); dir.create(dirname(out))
  saveRDS(x, out)
  out
}

test_that("count files with the same bins in another order give the same template; other bins stop the build", {
  bins <- ic_bins()
  c1 <- list(ranges = bins, count = c(10, 20, 30, 40), count_short = c(1, 2, 3, 4), count_all = c(11, 21, 31, 41))
  perm <- c(3, 1, 4, 2)
  c2 <- list(ranges = bins[perm], count = c1$count[perm] * 2, count_short = c1$count_short[perm] * 2,
             count_all = c1$count_all[perm] * 2)
  tpl <- JumbleCNV:::create_target_template(c1, TRUE, list(c1, c2))
  expect_identical(tpl$allcounts[[2]]$count, tpl$allcounts[[1]]$count * 2)
  expect_identical(tpl$allcounts[[2]]$count_all, tpl$allcounts[[1]]$count_all * 2)
  expect_identical(tpl$allcounts[[2]]$ranges, tpl$allcounts[[1]]$ranges)

  shifted <- c2; shifted$ranges <- GenomicRanges::shift(shifted$ranges, 1)
  expect_error(JumbleCNV:::create_target_template(c1, TRUE, list(c1, shifted)), "does not have the bins of the first")
  fewer <- lapply(c2, function(v) v[-1])
  expect_error(JumbleCNV:::create_target_template(c1, TRUE, list(c1, fewer)), "does not have the bins of the first")
})

test_that("BED names reach the bins whichever chromosome naming the counts have", {
  for (prefix in c("", "chr")) {
    c1 <- list(ranges = ic_bins(paste0(prefix, "1")), count = c(10, 20, 30, 40), count_short = c(1, 2, 3, 4),
               bed = data.table::data.table(target = 1L, bed_name = "GENE1", chromosome = "1", start = 1001L, end = 1200L))
    tpl <- JumbleCNV:::create_target_template(c1, FALSE, list(c1))
    expect_identical(tpl$targets$bed_name, c("", "GENE1", "", ""))
  }
})

test_that("count_all follows the repairs and the reordering of the other count vectors", {
  bins <- ic_bins()
  dup <- list(ranges = bins[c(1, 2, 2, 3, 4)], count = c(1, 2, 2, 3, 4), count_short = c(1, 2, 2, 3, 4),
              count_all = c(5, 6, 6, 7, 8))
  s <- suppressMessages(JumbleCNV:::sanitize_legacy_counts(dup))
  expect_identical(s$count_all, c(5, 6, 7, 8))
  rev <- list(ranges = bins[4:1], count = 4:1, count_short = 4:1, count_all = c(8, 7, 6, 5))
  r <- suppressMessages(JumbleCNV:::reorder_counts_to_reference(rev, list(ranges = bins)))
  expect_identical(r$count_all, c(5, 6, 7, 8))
  expect_identical(r$count, 1:4)
})

test_that("genome builds that disagree, or none named, stop the reference build", {
  fx <- ic_fixture()
  files <- fx$normals[1:2]
  with_field <- function(path, f) { x <- readRDS(path); x <- f(x); ic_save(x, basename(path)) }
  hg38 <- with_field(files[2], function(x) { x$genome <- "hg38"; x })
  expect_error(build_reference(c(files[1], hg38), annotation_source = "unused.RDS"), "different genome builds")
  expect_error(build_reference(files, annotation_source = "unused.RDS", genome = "hg38"), "differs from the build")
  unnamed <- vapply(files, function(p) with_field(p, function(x) { x$genome <- NULL; x }), character(1))
  expect_error(build_reference(unnamed, annotation_source = "unused.RDS"), "do not name their genome build")
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg19")
  longer <- with_field(files[2], function(x) { x$chromlength[1] <- x$chromlength[1] + 1; x })
  expect_error(build_reference(c(files[1], longer), annotation_source = "unused.RDS"), "chromosome lengths of another build")
})

test_that("run_jumble stops on a genome that differs from the reference's", {
  fx <- ic_fixture()
  expect_error(suppressMessages(run_jumble(fx$counts, file.path(fx$td, "reference.RDS"), output_dir = tempfile(),
                                           genome = "hg38", annotation_mode = "none")),
               "differs from the reference's build")
})

test_that("a BAM file with other chromosome lengths than the reference's is refused", {
  bam <- write_probe_bam(random_probe_records(50, 11))
  ref <- list(ranges = random_probe_bins(111), chromlength = probe_chrom_lengths, flag = 2816,
              count_source = "fragment_midpoint", genome = "hg19")
  ref$chromlength["1"] <- ref$chromlength["1"] + 10
  expect_error(suppressMessages(JumbleCNV:::generate_counts_from_bam(bam, ref, tempdir())),
               "Chromosome lengths in the BAM file differ")
})

test_that("counts from a BAM run against a targeted reference keep the target BED", {
  bam <- write_probe_bam(random_probe_records(200, 12))
  bed <- data.table::data.table(target = 1L, bed_name = "GENE1", chromosome = "1", start = 1L, end = 100L)
  ref <- list(ranges = random_probe_bins(112), chromlength = probe_chrom_lengths, count_source = "fragment_midpoint_inward",
              genome = "hg19", target_bed_file = "panel.bed", allcounts = list(list(bed = bed)))
  out <- tempfile(); dir.create(out)
  got <- suppressMessages(JumbleCNV:::generate_counts_from_bam(bam, ref, out))
  saved <- readRDS(list.files(out, pattern = "[.]counts[.]RDS$", full.names = TRUE))
  expect_identical(saved$target_bed_file, "panel.bed")
  expect_identical(saved$bed$bed_name, "GENE1")
  ref$target_bed_file <- "wgs"
  wgs <- suppressMessages(JumbleCNV:::generate_counts_from_bam(bam, ref, tempdir()))
  expect_null(wgs$target_bed_file)
  expect_null(wgs$bed)
})

test_that("whole-genome design is read from the exact value the builder records", {
  expect_true(JumbleCNV:::is_wgs_reference(list(target_bed_file = "wgs")))
  expect_false(JumbleCNV:::is_wgs_reference(list(target_bed_file = "/data/wgs_runs/panel.bed")))
  expect_false(JumbleCNV:::is_wgs_reference(list()))
  expect_identical(JumbleCNV:::reference_composition(list(target_bed_file = "/data/wgs_runs/panel.bed"))$design, "targeted")
})

test_that("the reference must hold at least two samples other than the query", {
  fx <- ic_fixture()
  q <- suppressMessages(read_counts(fx$counts, fx$reference))
  run_with <- function(allcounts) {
    ref <- fx$reference; ref$allcounts <- allcounts; ref$samples <- paste0("n", seq_along(allcounts))
    rf <- tempfile(fileext = ".RDS"); saveRDS(ref, rf)
    suppressMessages(run_jumble(fx$counts, rf, output_dir = tempfile(), annotation_mode = "none"))
  }
  expect_error(run_with(list(q, q)), "every reference sample")
  expect_error(run_with(fx$reference$allcounts[1]), "holds 1 sample\\(s\\) other than the query")
  expect_error(run_with(c(fx$reference$allcounts[1], list(q))), "holds 1 sample\\(s\\) other than the query")
})

test_that("a reference sample with the query's counts is left out, and the run equals one on the reference without it", {
  fx <- ic_fixture()
  q <- suppressMessages(read_counts(fx$counts, fx$reference))
  with_query <- fx$reference
  with_query$allcounts <- c(with_query$allcounts, list(q))
  with_query$samples <- c(with_query$samples, "query_copy.counts.RDS")
  run_on <- function(counts_file, ref) {
    rf <- tempfile(fileext = ".RDS"); saveRDS(ref, rf)
    out <- tempfile(); dir.create(out)
    suppressMessages(suppressWarnings(run_jumble(counts_file, rf, output_dir = out, annotation_mode = "none")))
    read <- function(pattern) data.table::fread(list.files(out, pattern = pattern, full.names = TRUE))
    list(bins = read("[.]jumble[.]csv$"), segments = read("[.]seg$"),
         n_reference = read("[.]manifest[.]tsv$")[item == "reference_samples"]$value)
  }
  n <- length(fx$reference$samples)
  left_out <- run_on(fx$counts, with_query)
  removed <- run_on(fx$counts, fx$reference)
  expect_identical(left_out$n_reference, as.character(n))
  expect_identical(left_out$bins, removed$bins)
  expect_identical(left_out$segments, removed$segments)
  # a query whose counts are no reference sample's keeps every reference sample, the added one included
  other <- file.path(fx$td, "samples", "test_sample_1.counts.RDS")
  kept <- run_on(other, with_query)
  expect_identical(kept$n_reference, as.character(n + 1L))
  expect_false(isTRUE(all.equal(kept$bins$log2, run_on(other, fx$reference)$bins$log2)))
})

test_that("a reference sample with the query's counts is left out, and the manifest describes the samples used", {
  fx <- ic_fixture()
  q <- suppressMessages(read_counts(fx$counts, fx$reference))
  ref <- fx$reference
  n <- length(ref$allcounts)
  ref$allcounts <- c(ref$allcounts, list(q))
  ref$samples <- paste0("n", seq_len(n + 1))
  ref$sample_metadata <- data.table::data.table(sample = ref$samples, specimen_type = NA_character_,
                                                assay = NA_character_, batch = c(rep("b1", n), "b2"))
  ref$composition <- JumbleCNV:::reference_composition(ref)
  rf <- tempfile(fileext = ".RDS"); saveRDS(ref, rf)
  out <- tempfile()
  suppressMessages(run_jumble(fx$counts, rf, output_dir = out, annotation_mode = "none"))
  m <- data.table::fread(list.files(out, pattern = "[.]manifest[.]tsv$", full.names = TRUE))
  v <- setNames(m$value, m$item)
  expect_identical(v[["reference_samples"]], as.character(n))
  expect_identical(v[["reference_batches"]], paste0("b1:", n))

  # with long fragments excluded, the counts compared are count_medium
  ref$allcounts[[n + 1]]$count[1] <- ref$allcounts[[n + 1]]$count[1] + 1L
  saveRDS(ref, rf)
  out <- tempfile()
  suppressMessages(run_jumble(fx$counts, rf, output_dir = out, annotation_mode = "none", exclude_long_fragments = TRUE))
  m <- data.table::fread(list.files(out, pattern = "[.]manifest[.]tsv$", full.names = TRUE))
  expect_identical(m$value[m$item == "reference_samples"], as.character(n))
})

test_that("a bin group with median count zero is dropped with a message, and no bins left stops normalisation", {
  targets <- data.table::data.table(bin = 1:20, chromosome = "1", is_target = rep(c(TRUE, FALSE), each = 10),
                                    count = c(rep(100, 10), 0, 0, 0, 0, 0, 0, 5, 5, 5, 5))
  expect_message(kept <- JumbleCNV:::filter_bins_by_coverage(targets), "median count of the background bins is zero")
  expect_identical(kept$bin, 1:10)
  expect_error(JumbleCNV:::normalize_sample(targets, list(valid_bins = integer(0))), "No bin passed the coverage filter")
})

test_that("check_counts refuses empty, missing, negative and non-numeric counts, and the TSV writer checks first", {
  base <- list(ranges = ic_bins(n = 2), count = c(10, 20), count_short = c(1, 2))
  issues <- function(x) check_counts(x)$issues
  expect_true(check_counts(base)$usable)
  expect_match(issues(modifyList(base, list(count = c(NA, 20)))), "missing value", all = FALSE)
  expect_match(issues(modifyList(base, list(count = c(-1, 20)))), "negative", all = FALSE)
  expect_match(issues(modifyList(base, list(count = c("a", "b")))), "not numeric", all = FALSE)
  expect_match(issues(c(base[c("ranges", "count")], list(count_short = NULL))), "missing required field", all = FALSE)
  expect_match(issues(list(ranges = GenomicRanges::GRanges(), count = numeric(0), count_short = numeric(0))), "no bins", all = FALSE)
  expect_match(issues(modifyList(base, list(ranges = data.frame(a = 1:2)))), "not a GRanges", all = FALSE)
  expect_error(write_counts_tsv(modifyList(base, list(count = 10)), tempfile(fileext = ".counts.tsv")), "cannot be written")
})

test_that("the X panel correction is skipped with a message when it cannot be estimated, and stays within the clamp", {
  x_targets <- function(n_windows = 20, bg = TRUE) {
    pos <- seq_len(n_windows) * 1e6
    rows <- data.table::data.table(chromosome = "X", start = c(pos, pos + 1000), is_target = TRUE,
                                   is_tiled = rep(c(FALSE, TRUE), each = n_windows), log2 = rep(c(0, 6), each = n_windows))
    if (bg) rows <- rbind(rows, data.table::data.table(chromosome = "X", start = pos + 5e5 - 1, is_target = FALSE,
                                                       is_tiled = FALSE, log2 = 3))
    rows
  }
  t0 <- x_targets(bg = FALSE)
  expect_message(same <- JumbleCNV:::apply_x_chromosome_correction(data.table::copy(t0), FALSE), "not applied")
  expect_identical(same$log2, t0$log2)
  t1 <- JumbleCNV:::apply_x_chromosome_correction(x_targets(), FALSE)
  expect_identical(sort(unique(t1[is_target == TRUE]$log2)), c(3, 7))
  expect_identical(unique(t1[is_target == FALSE]$log2), 3)
  expect_identical(JumbleCNV:::apply_x_chromosome_correction(x_targets(), TRUE)$log2, x_targets()$log2)
})

test_that("target BED files: a first interval on X is kept, metadata lines are skipped, no interval stops", {
  bed_file <- function(lines) { f <- tempfile(fileext = ".bed"); writeLines(lines, f); f }
  b1 <- JumbleCNV:::load_target_bed(bed_file(c("X\t100\t200\tA", "1\t300\t400\tB")))
  expect_identical(b1$chromosome, c("X", "1"))
  b2 <- JumbleCNV:::load_target_bed(bed_file(c("track name=panel", "browser position chr1", "# comment", "chr1\t1\t100")))
  expect_identical(nrow(b2), 1L)
  b3 <- JumbleCNV:::load_target_bed(bed_file(c("chrom\tstart\tend", "1\t1\t100")))
  expect_identical(nrow(b3), 1L)
  expect_error(JumbleCNV:::load_target_bed(bed_file(c("track name=panel", "# nothing"))), "holds no intervals")
})
