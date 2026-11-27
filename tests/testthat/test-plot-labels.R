library(testthat)
library(JumbleCNV)

# Somatic variant labels on the SNP panels are drawn with ggplot2::geom_label.
# This renders the genome plot with a synthetic somatic table that produces labels, so the label layer is exercised.

test_that("the genome plot renders with somatic labels", {
  td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
  if (td == "") td <- "inst/testdata/gene_panel"
  skip_if(!file.exists(file.path(td, "reference.RDS")), "Fixture not found")
  out <- tempfile(); dir.create(out)
  res <- suppressMessages(run_jumble(file.path(td, "samples", "test_sample_1.counts.RDS"), file.path(td, "reference.RDS"),
                                     output_dir = out, snp_vcf = file.path(td, "samples", "test_sample_1.vcf.gz"),
                                     annotation_mode = "none"))
  targets <- data.table::as.data.table(res$targets)
  segments <- data.table::as.data.table(res$segments)
  bins <- targets[is_target == TRUE & !is.na(log2)]$bin[c(5, 40, 90)]
  targets[, selected_genes := NA_character_]
  targets[bin %in% bins, selected_genes := paste0("GENE", seq_along(bins))]
  somatic <- data.table::data.table(
    bin = bins, AF = c(0.35, 0.9, 0.5), REF = c("A", "C", "G"), ALT = c("T", "CA", "G"),
    SYMBOL = paste0("GENE", seq_along(bins)), CANONICAL = "YES", effect = c("hotspot", "high-impact", "hotspot"),
    Consequence = c("missense_variant", "stop_gained", "frameshift_variant"),
    Protein_position = c("12", "600", "88"), Amino_acids = c("A/T", "Q/*", "K/X"))
  # the synthetic table yields three labels
  t2 <- data.table::copy(targets)[!is.na(log2)][, gpos := seq_len(.N)]
  expect_null(JumbleCNV:::prepare_somatic_data(data.table::copy(somatic), t2)$somatic_labels)
  gene_table <- data.table::data.table(symbol = paste0("GENE", seq_along(bins)), name = paste0("GENE", seq_along(bins)), label = NA_character_)
  prep <- JumbleCNV:::prepare_somatic_data(data.table::copy(somatic), t2, JumbleCNV:::gene_list_names(gene_table))
  expect_equal(nrow(prep$somatic_labels), 3)
  expect_true(all(grepl("^GENE[123]:", prep$somatic_labels$label)))
  snp_table <- data.table::fread(file.path(out, "test_sample_1.jumble_snps.csv"))
  png_file <- file.path(out, "labels.png")
  expect_no_error(suppressWarnings(plot_results(targets, segments, reference = NULL, snp_table = snp_table,
                                                output_file = png_file, title = "labels", somatic_table = somatic,
                                                gene_table = gene_table)))
  expect_true(file.exists(png_file))
  expect_gt(file.size(png_file), 10000)
})
