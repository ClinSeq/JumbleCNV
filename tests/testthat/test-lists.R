# Gene lists and hotspot lists are optional user inputs; the package ships neither. The lists here are made up.

annotation_fixture <- function() {
  data.table::data.table(`Gene stable ID` = c("ENSG01", "ENSG02", "ENSG03"), `Gene name` = c("OLDNAME", "GENEB", "GENEC"),
                         `Chromosome/scaffold name` = c("1", "1", "2"), `Gene start (bp)` = c(100, 1000, 500),
                         `Gene end (bp)` = c(200, 2000, 900), gene_biotype = "protein_coding")
}

test_that("a gene list is read with its optional columns and labels joined per symbol", {
  gl <- JumbleCNV:::read_gene_list(data.frame(symbol = c("GENEA", "GENEB", "GENEB"), previous_symbols = c("OLDNAME|OLDER", NA, NA),
                                              label = c("simulated_loss", "simulated_gain", "x"), ensembl_gene_id = c(NA, "ENSG02.4", NA)))
  expect_identical(gl$symbol, c("GENEA", "GENEB"))
  expect_identical(gl$label, c("simulated_loss", "simulated_gain/x"))
  expect_identical(gl$previous_symbols[[1]], c("OLDNAME", "OLDER"))
  expect_identical(gl$ensembl_gene_id, c(NA, "ENSG02"))
  f <- tempfile(fileext = ".tsv")
  data.table::fwrite(data.table::data.table(symbol = "GENEC"), f, sep = "\t")
  expect_identical(JumbleCNV:::read_gene_list(f)$symbol, "GENEC")
  expect_null(JumbleCNV:::read_gene_list(NULL))
  expect_error(JumbleCNV:::read_gene_list(data.frame(gene = "X")), "no 'symbol' column")
  expect_error(JumbleCNV:::read_gene_list(data.frame(symbol = "X", label = "a b")), "letters, digits")
  expect_error(JumbleCNV:::read_gene_list(file.path(tempdir(), "missing.tsv")), "existing")
})

test_that("a gene list is placed by Ensembl id, then symbol, then previous symbol", {
  gl <- JumbleCNV:::read_gene_list(data.frame(symbol = c("GENEA", "RENAMED", "GENEC", "ABSENT"),
                                              previous_symbols = c("OLDNAME", NA, NA, NA),
                                              ensembl_gene_id = c(NA, "ENSG02", NA, NA), label = c("l1", NA, "l3", NA)))
  expect_message(gt <- JumbleCNV:::resolve_gene_list(gl, annotation_fixture()), "1 of 4 symbols")
  data.table::setkey(gt, symbol)
  expect_identical(gt$symbol, c("GENEA", "GENEC", "RENAMED"))
  expect_identical(gt$name, c("OLDNAME", "GENEC", "GENEB"))
  expect_identical(gt$gene_id, c("ENSG01", "ENSG03", "ENSG02"))
  expect_warning(expect_null(JumbleCNV:::resolve_gene_list(gl, NULL)), "no gene annotation")
})

test_that("segments get band and genes without a gene list, and relevance from one", {
  segments <- data.table::data.table(chromosome = c("1", "2"), start = c(1, 5), end = c(4, 9), mean = c(0, 0),
                                     start_pos = c(50, 400), end_pos = c(2500, 1000), genes = "", relevance = "")
  cyto <- data.table::data.table(chromosome = c("1", "2"), start = c(1, 1), end = c(5000, 5000), band = c("p36.33", "p25.3"))
  exons <- data.table::data.table(`Gene stable ID` = c("ENSG01", "ENSG03"), `Chromosome/scaffold name` = c("1", "2"),
                                  `Exon region start (bp)` = c(120, 600), `Exon region end (bp)` = c(150, 650))
  no_list <- JumbleCNV:::annotate_segments(data.table::copy(segments), NULL, exons, annotation_fixture(), cyto)
  expect_identical(no_list$band, c("1p36.33", "2p25.3"))
  expect_identical(no_list$genes, c("OLDNAME,GENEB", "GENEC"))
  expect_identical(no_list$relevance, c("", ""))
  gt <- suppressMessages(JumbleCNV:::resolve_gene_list(
    JumbleCNV:::read_gene_list(data.frame(symbol = c("GENEA", "GENEC"), previous_symbols = c("OLDNAME", NA), label = c("simulated_loss", NA))),
    annotation_fixture()))
  with_list <- JumbleCNV:::annotate_segments(data.table::copy(segments), gt, exons, annotation_fixture(), cyto)
  expect_identical(with_list$relevance, c("GENEA|simulated_loss", "GENEC"))
  expect_identical(with_list$genes, no_list$genes)
})

test_that("a segment that rolls its genes up still lists every listed gene whose exons it overlaps", {
  g <- 1:13
  allgenes <- data.table::data.table(`Gene stable ID` = sprintf("ENSG%02d", g), `Gene name` = sprintf("GENE%02d", g),
                                     `Chromosome/scaffold name` = "1", `Gene start (bp)` = g * 10000,
                                     `Gene end (bp)` = g * 10000 + 1000, gene_biotype = "protein_coding")
  exons <- data.table::data.table(`Gene stable ID` = sprintf("ENSG%02d", g), `Chromosome/scaffold name` = "1",
                                  `Exon region start (bp)` = g * 10000 + 100, `Exon region end (bp)` = g * 10000 + 200)
  gt <- suppressMessages(JumbleCNV:::resolve_gene_list(
    JumbleCNV:::read_gene_list(data.frame(symbol = c("GENE05", "GENE11", "GENE12", "GENE13"),
                                          label = c("simulated_loss", NA, NA, NA))), allgenes))
  segments <- data.table::data.table(chromosome = "1", start = c(1, 50), end = c(49, 80), mean = 0,
                                     start_pos = c(5000, 120051), end_pos = c(120050, 140000), genes = "", relevance = "")
  out <- JumbleCNV:::annotate_segments(segments, gt, exons, allgenes, NULL)
  expect_identical(out$genes, c("12 genes", "GENE12,GENE13"))
  expect_setequal(strsplit(out$relevance[1], ",")[[1]], c("GENE05|simulated_loss", "GENE11"))   # GENE12 only by intron
  expect_identical(out$relevance[2], "GENE12,GENE13")
})

test_that("a hotspot list is read as protein and genomic rows and checked", {
  hl <- JumbleCNV:::read_hotspot_list(data.frame(symbol = c("GENEA", "GENEB", NA), protein_start = c("12", "40", NA),
                                                 protein_end = c(NA, "45", NA), consequence = c("Missense", "inframe", NA),
                                                 transcript = c("ENST01.2", NA, NA), chromosome = c(NA, NA, "chr5"),
                                                 start = c(NA, NA, "1000")))
  expect_identical(hl$protein$protein_end, c(12L, 45L))
  expect_identical(hl$protein$consequence, c("missense", "inframe"))
  expect_identical(hl$protein$transcript, c("ENST01", NA))
  expect_identical(hl$genomic$chromosome, "5")
  expect_equal(hl$genomic$end, 1000)
  expect_error(JumbleCNV:::read_hotspot_list(data.frame(symbol = "G", protein_start = "3", consequence = "stop")), "missense")
  expect_error(JumbleCNV:::read_hotspot_list(data.frame(chromosome = "1", start = "5", ref = "A")), "both ref and alt")
  expect_error(JumbleCNV:::read_hotspot_list(data.frame(note = "x")), "no usable rows")
  expect_equal(JumbleCNV:::read_hotspot_list(data.frame(chromosome = 1, start = 100000))$genomic$start, 100000)
})

test_that("listed variants are matched by gene, position, consequence class, transcript or allele", {
  hl <- JumbleCNV:::read_hotspot_list(data.frame(
    symbol = c("GENEA", "GENEB", "GENEC", NA, NA), protein_start = c("12", "40", "7", NA, NA), protein_end = c(NA, "45", NA, NA, NA),
    consequence = c("missense", "inframe", "missense", NA, NA), transcript = c(NA, NA, "ENST09", NA, NA),
    chromosome = c(NA, NA, NA, "5", "7"), start = c(NA, NA, NA, "1000", "2000"), end = c(NA, NA, NA, NA, "2010"),
    ref = c(NA, NA, NA, "G", NA), alt = c(NA, NA, NA, "A", NA)))
  dt <- data.table::data.table(
    chromosome = c("1", "1", "1", "1", "1", "1", "5", "5", "7", "7"),
    start = c(10, 11, 12, 13, 14, 15, 1000, 1000, 2005, 1990),
    REF = c("C", "C", "CAG", "CAGAG", "T", "T", "G", "G", "AT", "A"), ALT = c("T", "A", "C", "C", "A", "A", "A", "T", "A", "G"),
    SYMBOL = c("GENEA", "GENEA", "GENEB", "GENEB", "GENEC", "GENEC", "", "", "", ""),
    Consequence = c("missense_variant", "stop_gained", "inframe_deletion", "inframe_deletion", "missense_variant", "missense_variant",
                    "upstream_gene_variant", "upstream_gene_variant", "frameshift_variant", "intron_variant"),
    Protein_position = c("12/300", "12/300", "41-42/500", "44-47/500", "7/90", "7/90", "", "", "", ""),
    Feature = c("", "", "", "", "ENST09.3", "ENST05", "", "", "", ""))
  expect_identical(JumbleCNV:::match_hotspots(dt, hl), c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, TRUE, FALSE))
  expect_identical(JumbleCNV:::match_hotspots(dt, NULL), rep(FALSE, nrow(dt)))
})

test_that("copy number and JumbleHRD are identical with and without lists, and the manifest records the lists", {
  out <- tempfile("lists_"); dir.create(out)
  fx <- annotated_panel_reference(out)
  td <- fx$td; ref_file <- fx$ref_file
  gene_file <- file.path(out, "genes.tsv")
  expect_gt(nrow(planted_gene_list(fx, gene_file)), 0)
  hot_file <- file.path(out, "hotspots.tsv")
  data.table::fwrite(data.table::data.table(chromosome = "1", start = 17345300), hot_file, sep = "\t")

  sample_file <- file.path(td, "samples", "test_sample_1.counts.RDS")
  plain <- suppressMessages(run_jumble(sample_file, ref_file, output_dir = file.path(out, "plain")))
  listed <- suppressMessages(run_jumble(sample_file, ref_file, output_dir = file.path(out, "listed"),
                                        gene_list = gene_file, hotspot_list = hot_file))
  num <- function(x) { x <- data.table::as.data.table(x); x[, names(x)[vapply(x, is.numeric, logical(1))], with = FALSE] }
  expect_identical(num(listed$targets), num(plain$targets))
  expect_identical(num(listed$segments), num(plain$segments))
  expect_identical(listed$hrd, plain$hrd)
  expect_identical(listed$variability, plain$variability)
  expect_true(all(plain$segments$relevance == ""))
  expect_true(any(grepl("|simulated_", listed$segments$relevance, fixed = TRUE)))
  expect_identical(listed$segments$genes, plain$segments$genes)
  expect_true(any(plain$segments$genes != ""))
  m <- setNames(listed$manifest$value, listed$manifest$item)
  expect_identical(unname(m[c("gene_list", "hotspot_list")]), c("genes.tsv", "hotspots.tsv"))
  expect_identical(unname(m["gene_list_md5"]), unname(tools::md5sum(gene_file)))
  m0 <- setNames(plain$manifest$value, plain$manifest$item)
  expect_true(is.na(m0[["gene_list"]]) && is.na(m0[["hotspot_list"]]))
})

test_that("a gene list stored in an older reference is not used", {
  ref <- list(target_bed_file = "mock.bed",
              cancergenes_clinseq = data.table::data.table(hugo_symbol = "GENE1", ANNOT = "ONCO", chromosome = "1", start = 1, end = 2))
  expect_message(norm <- JumbleCNV:::normalize_reference_object(ref), "not used")
  expect_null(norm$annotation_resources$cancergenes_clinseq)
})

test_that("the list and score-table helpers other packages call are exported", {
  root <- dirname(system.file("NAMESPACE", package = "JumbleCNV"))
  exports <- parseNamespaceFile(basename(root), dirname(root))$exports
  expect_true(all(c("read_gene_list", "read_hotspot_list", "match_hotspots", "gene_list_names",
                    "check_hrd_score_table") %in% exports))
})
