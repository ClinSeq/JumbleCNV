# The panel fixture's reference with the vignette's chromosome 1-2 gene annotation added, and a made-up gene list:
# the genes of the events planted in test_sample_1, labelled by direction.

annotated_panel_reference <- function(dir) {
  td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
  if (td == "") td <- "inst/testdata/gene_panel"
  annot_file <- system.file("extdata", "gene_annotation_hg19_chr1_chr2.rds", package = "JumbleCNV")
  if (annot_file == "") annot_file <- "inst/extdata/gene_annotation_hg19_chr1_chr2.rds"
  testthat::skip_if(!file.exists(file.path(td, "reference.RDS")) || !file.exists(annot_file), "Fixture not found")
  ref <- readRDS(file.path(td, "reference.RDS"))
  annot <- readRDS(annot_file)
  ref$allgenes <- annot$allgenes
  ref$allexons <- annot$allexons
  ref_file <- file.path(dir, "annotated.reference.RDS")
  saveRDS(ref, ref_file)
  list(ref_file = ref_file, td = td, allgenes = data.table::as.data.table(annot$allgenes))
}

planted_gene_list <- function(fx, file) {
  ev <- data.table::fread(file.path(fx$td, "truth", "planted_events.tsv"))[sample == "test_sample_1"]
  ag <- fx$allgenes
  genes <- data.table::rbindlist(lapply(seq_len(nrow(ev)), function(k) {
    hit <- ag[as.character(`Chromosome/scaffold name`) == as.character(ev$chromosome[k]) &
                `Gene end (bp)` >= ev$start[k] & `Gene start (bp)` <= ev$end[k]]
    data.table::data.table(symbol = hit$`Gene name`, label = if (ev$tumour_copies[k] > 2) "simulated_gain" else "simulated_loss")
  }))
  genes <- unique(genes, by = "symbol")
  data.table::fwrite(genes, file, sep = "\t")
  genes
}
