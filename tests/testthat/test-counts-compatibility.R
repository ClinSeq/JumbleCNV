library(testthat)
library(JumbleCNV)

# Counts files of every released shape stay readable and give identical results (inst/schema/counts_schema.md). The
# historical variants are derived here from the synthetic fixture by changing shape only, never a count. Every
# historical shape is of the kind "fragment_midpoint", so the fixture is used relabelled as that kind.

fixture_paths <- function() {
  td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
  if (td == "") td <- "inst/testdata/gene_panel"
  dir <- file.path(tempdir(), "flagged_kind_fixture")
  counts <- file.path(dir, "test_sample_2.counts.RDS"); reference <- file.path(dir, "reference.RDS")
  if (!file.exists(reference) && file.exists(file.path(td, "reference.RDS"))) {
    dir.create(dir, showWarnings = FALSE)
    saveRDS(as_flagged_kind(readRDS(file.path(td, "samples", "test_sample_2.counts.RDS"))), counts)
    saveRDS(as_flagged_kind(readRDS(file.path(td, "reference.RDS"))), reference)
  }
  list(td = td, counts = counts, reference = reference)
}

run_counts <- function(counts_path, reference_path) {
  out <- tempfile(); dir.create(out)
  res <- suppressMessages(run_jumble(counts_path, reference_path, output_dir = out, snp_vcf = NULL, annotation_mode = "none"))
  data.table::as.data.table(res$targets)[, .(chromosome, start, end, count, log2)]
}

variants <- function(current) {
  v <- list()
  minimal <- current[c("input_bam_file", "ranges", "chromlength", "count", "count_short")]
  v$legacy_two_windows <- minimal                                              # before count_medium, flag, genome, bed
  v$legacy_count_all <- c(minimal, list(count_all = current$count))             # the earlier name alongside
  dup <- current                                                                # one exact-duplicate bin and one phantom
  n <- length(dup$ranges)                                                       # background bin overlapping targets
  pick <- 10L
  tgt <- dup$ranges[GenomicRanges::width(dup$ranges) < 1e5 & as.character(GenomicRanges::seqnames(dup$ranges)) == "1"][1]
  bg_offsets <- GenomicRanges::start(dup$ranges[GenomicRanges::width(dup$ranges) >= 1e5 &
                                                  as.character(GenomicRanges::seqnames(dup$ranges)) == "1"]) %% 1e6
  ph_start <- GenomicRanges::start(tgt) - 400000L
  while ((ph_start %% 1e6) %in% bg_offsets) ph_start <- ph_start + 1L
  phantom <- GenomicRanges::GRanges("1", IRanges::IRanges(ph_start, ph_start + 999999L))
  extra <- c(dup$ranges[pick], phantom)
  dup$ranges <- c(dup$ranges, extra)
  for (f in c("count", "count_short", "count_medium")) dup[[f]] <- c(dup[[f]], dup[[f]][pick], 0L)
  v$legacy_artefacts <- dup
  ucsc <- current                                                               # UCSC chromosome names
  GenomeInfoDb::seqlevelsStyle(ucsc$ranges) <- "UCSC"
  names(ucsc$chromlength) <- paste0("chr", names(ucsc$chromlength))
  v$ucsc_names <- ucsc
  perm <- sample.int(n)                                                         # bins in another order
  shuffled <- current
  shuffled$ranges <- shuffled$ranges[perm]
  for (f in c("count", "count_short", "count_medium")) shuffled[[f]] <- shuffled[[f]][perm]
  v$shuffled_order <- shuffled
  v
}

test_that("every historical counts shape gives results identical to the current shape", {
  p <- fixture_paths()
  skip_if(!file.exists(p$counts), "Fixture not found")
  set.seed(1)
  current <- readRDS(p$counts)
  baseline <- run_counts(p$counts, p$reference)
  for (nm in names(variants(current))) {
    vpath <- tempfile(pattern = nm, fileext = ".counts.RDS")
    saveRDS(variants(current)[[nm]], vpath)
    result <- run_counts(vpath, p$reference)
    expect_equal(result, baseline, info = nm)
  }
})

test_that("check_counts reports each variant's shape and the repairs read_counts applies", {
  p <- fixture_paths()
  skip_if(!file.exists(p$counts), "Fixture not found")
  set.seed(1)
  current <- readRDS(p$counts)
  v <- variants(current)
  reference <- readRDS(p$reference)

  chk <- check_counts(current, reference)
  expect_true(chk$usable); expect_equal(chk$count_source, "fragment_midpoint"); expect_equal(chk$duplicate_bins, 0L)
  expect_true(startsWith(chk$variant, "schema 1"))

  chk <- check_counts(v$legacy_two_windows, reference)
  expect_true(chk$usable); expect_equal(chk$counts_schema_version, "legacy")
  expect_true("count_medium" %in% chk$fields_missing); expect_false(any(grepl("count_medium", chk$repairs)))
  expect_true(any(grepl("count_source absent", chk$repairs)))

  chk <- check_counts(v$legacy_artefacts, reference)
  expect_true(chk$usable); expect_equal(chk$duplicate_bins, 1L); expect_gte(chk$phantom_bins, 1L)

  chk <- check_counts(v$ucsc_names, reference)
  expect_true(chk$usable); expect_equal(chk$chromosome_style, "UCSC")
  expect_true(any(grepl("converted from UCSC", chk$repairs)))

  chk <- check_counts(v$shuffled_order, reference)
  expect_true(chk$usable); expect_true(any(grepl("reordered", chk$repairs)))

  expect_output(print(chk), "Counts check")
})

test_that("kinds of count are never mixed", {
  skip_if_not_installed("BSgenome.Hsapiens.UCSC.hg19")
  p <- fixture_paths()
  skip_if(!file.exists(p$counts), "Fixture not found")
  other <- readRDS(p$counts)
  other$count_source <- "depth_track"
  expect_error(read_counts(other, p$reference), "never mixed")
  chk <- check_counts(other, readRDS(p$reference))
  expect_false(chk$usable)

  # build_reference refuses count files of different kinds
  ref_dir <- file.path(fixture_paths()$td, "reference")
  files <- list.files(ref_dir, pattern = "counts\\.RDS$", full.names = TRUE)
  skip_if(length(files) < 2, "Reference count files not found")
  tmp <- tempfile(); dir.create(tmp)
  mixed <- readRDS(files[2]); mixed$count_source <- "depth_track"
  mixed_path <- file.path(tmp, "mixed.counts.RDS"); saveRDS(mixed, mixed_path)
  annotation_file <- file.path(tmp, "empty_annotation.RDS")
  saveRDS(list(allgenes = data.table::data.table(), allexons = data.table::data.table(),
               cancergenes_clinseq = data.table::data.table()), annotation_file)
  expect_error(build_reference(c(files[1], mixed_path), annotation_source = annotation_file, genome = "hg19",
                               output_file = file.path(tmp, "ref.RDS")), "different kinds")
})

test_that("a reference missing a bin from the counts is an error, not a gap", {
  p <- fixture_paths()
  skip_if(!file.exists(p$counts), "Fixture not found")
  short <- readRDS(p$counts)
  short$ranges <- short$ranges[-5]
  for (f in c("count", "count_short", "count_medium")) short[[f]] <- short[[f]][-5]
  expect_error(read_counts(short, p$reference), "no matching bin")
})

test_that("the TSV counts format round-trips and runs identically", {
  p <- fixture_paths()
  skip_if(!file.exists(p$counts), "Fixture not found")
  current <- readRDS(p$counts)
  tsv <- tempfile(fileext = ".counts.tsv.gz")
  write_counts_tsv(current, tsv)
  back <- JumbleCNV:::read_counts_tsv(tsv)
  expect_identical(back$count, current$count)
  expect_identical(back$count_short, current$count_short)
  expect_identical(back$count_medium, current$count_medium)
  expect_identical(bin_definition_digest(back$ranges), bin_definition_digest(current$ranges))
  expect_identical(back$chromlength, current$chromlength)
  expect_equal(back$genome, current$genome); expect_equal(back$flag, current$flag)
  expect_equal(nrow(back$bed), nrow(current$bed))
  expect_equal(back$count_source, "fragment_midpoint")
  hdr <- readLines(tsv, n = 2)
  expect_identical(hdr[1], "#jumble_counts_tsv=1")
  baseline <- run_counts(p$counts, p$reference)
  expect_equal(run_counts(tsv, p$reference), baseline)
})

test_that("outputs of a TSV counts input are named without the counts suffix", {
  p <- fixture_paths()
  skip_if(!file.exists(p$counts), "Fixture not found")
  out <- tempfile(); dir.create(out)
  tsv <- file.path(out, "s.bam.counts.tsv.gz")
  write_counts_tsv(readRDS(p$counts), tsv)
  res <- suppressMessages(run_jumble(tsv, p$reference, output_dir = out, annotation_mode = "none"))
  expect_identical(res$manifest$value[res$manifest$item == "sample"], "s")
  expect_true(file.exists(file.path(out, "s.jumble.csv")))
})

test_that("counts generated from a BAM carry the kind and schema version", {
  bam <- system.file("extdata", "test_sample.bam", package = "JumbleCNV")
  if (bam == "") bam <- "inst/extdata/test_sample.bam"
  skip_if(!file.exists(bam), "Fixture BAM not found")
  bed <- system.file("testdata", "gene_panel", "synthetic_panel.bed", package = "JumbleCNV")
  if (bed == "") bed <- "inst/testdata/gene_panel/synthetic_panel.bed"
  counts <- generate_counts(bam, target_bed = bed)
  expect_equal(counts$count_source, "fragment_midpoint_inward")
  expect_equal(counts$counts_schema_version, "1")
  bundled <- file.path(dirname(bed), c("samples/test_sample_1.counts.RDS", "reference.RDS"))
  for (f in bundled) expect_identical(JumbleCNV:::count_source_of(readRDS(f)), counts$count_source)   # as the vignette relies on
})
