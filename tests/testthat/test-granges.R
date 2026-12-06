td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
if (td == "") td <- "inst/testdata/gene_panel"
bam <- system.file("extdata", "test_sample.bam", package = "JumbleCNV")
if (bam == "") bam <- "inst/extdata/test_sample.bam"

test_that("target regions given as a GRanges count as the same regions given as a BED file", {
  bed_file <- file.path(td, "synthetic_panel.bed")
  bed <- data.table::fread(bed_file, header = FALSE)
  gr <- GenomicRanges::GRanges(bed$V1, IRanges::IRanges(bed$V2 + 1L, bed$V3), name = bed$V4)
  from_file <- generate_counts(bam, target_bed = bed_file)
  from_gr <- generate_counts(bam, target_bed = gr)
  expect_identical(from_gr$ranges, from_file$ranges)
  expect_identical(from_gr$count, from_file$count)
  expect_identical(from_gr$bed, from_file$bed)
  expect_identical(from_gr$target_bed_file, "GRanges")
})

test_that("the panel BED holds annotated exons as zero-based starts and one-based ends", {
  annot_file <- system.file("extdata", "gene_annotation_hg19_chr1_chr2.rds", package = "JumbleCNV")
  if (annot_file == "") annot_file <- "inst/extdata/gene_annotation_hg19_chr1_chr2.rds"
  exons <- data.table::as.data.table(readRDS(annot_file)$allexons)
  bed <- data.table::fread(file.path(td, "synthetic_panel.bed"), header = FALSE)
  expect_true(all(paste(bed$V4, bed$V2 + 1L) %in% paste(exons$`Gene name`, exons$`Exon region start (bp)`)))
  expect_true(all(paste(bed$V4, bed$V3) %in% paste(exons$`Gene name`, exons$`Exon region end (bp)`)))
})

test_that("segments and bins come back as GRanges on genomic coordinates", {
  res <- suppressMessages(run_jumble(file.path(td, "samples", "test_sample_1.counts.RDS"), file.path(td, "reference.RDS"),
                                     output_dir = tempfile(), annotation_mode = "none"))
  seg <- jumble_granges(res, "segments")
  expect_s4_class(seg, "GRanges")
  expect_length(seg, nrow(res$segments))
  expect_identical(GenomicRanges::start(seg), as.integer(res$segments$start_pos))
  expect_identical(GenomicRanges::end(seg), as.integer(res$segments$end_pos))
  expect_identical(seg$first_bin, res$segments$start)
  bins <- jumble_granges(res$targets, "targets")
  expect_length(bins, nrow(res$targets))
  expect_identical(GenomicRanges::start(bins), as.integer(res$targets$start))
})
