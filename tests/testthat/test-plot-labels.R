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

test_that("on the depth panel a somatic variant sits at its site's read depth, also beyond the SNP sites' depths, and is left off without one", {
  td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
  if (td == "") td <- "inst/testdata/gene_panel"
  skip_if(!file.exists(file.path(td, "reference.RDS")), "Fixture not found")
  out <- tempfile(); dir.create(out)
  res <- suppressMessages(run_jumble(file.path(td, "samples", "test_sample_1.counts.RDS"), file.path(td, "reference.RDS"),
                                     output_dir = out, snp_vcf = file.path(td, "samples", "test_sample_1.vcf.gz"),
                                     annotation_mode = "none"))
  targets <- data.table::as.data.table(res$targets)
  segments <- data.table::as.data.table(res$segments)
  gene_table <- data.table::data.table(symbol = paste0("GENE", 1:3), name = paste0("GENE", 1:3), label = NA_character_)
  JumbleCNV:::annotate_targets(targets, gene_table)
  chr <- JumbleCNV:::prepare_chromosome_data(targets, NULL)
  targets <- JumbleCNV:::add_genomic_positions(targets, segments, chr$chroms)$targets
  targets <- JumbleCNV:::prepare_snp_data(data.table::fread(file.path(out, "test_sample_1.jumble_snps.csv")), targets)
  # never a bin count; the first shallower and the third far deeper than the SNP sites' axis, as in an amplified gene
  med <- stats::median(targets$DP, na.rm = TRUE)
  depth <- c(2.5, round(med * 1.25) + 0.5, round(4 * max(targets$DP, na.rm = TRUE)) + 0.5)
  expect_gt(max(1, min(stats::quantile(targets$DP, 0.01, na.rm = TRUE), med / 3)), depth[1])
  bins <- targets[is_target == TRUE & !is.na(log2)]$bin[c(5, 40, 90, 120)]
  somatic <- data.table::data.table(
    bin = bins, AF = c(0.35, 0.2, 0.5, 0.6), REF = "A", ALT = "T", DP = c(depth[1:2], NA, depth[3]),
    SYMBOL = paste0("GENE", c(1:3, 1)), CANONICAL = "YES", effect = "hotspot", Consequence = "missense_variant",
    Protein_position = c("12", "600", "88", "61"), Amino_acids = c("A/T", "Q/K", "K/E", "Q/L"))
  prep <- JumbleCNV:::prepare_somatic_data(somatic, targets, JumbleCNV:::gene_list_names(gene_table))
  p <- JumbleCNV:::create_snp_plots(targets, JumbleCNV:::prepare_cancergenes_summary(targets), chr$chroms,
                                    chr$chroms_order, prep$somatic_plot, prep$somatic_labels,
                                    JumbleCNV:::prepare_yaxis_params(targets), JumbleCNV:::setup_plot_theme())
  layer_of <- function(plot, geom) which(vapply(plot$layers, function(l) inherits(l$geom, geom), logical(1)))
  red <- function(plot) which(vapply(plot$layers, function(l) identical(l$aes_params$colour, "red"), logical(1)))
  expect_equal(sort(10^ggplot2::layer_data(p$depth_alleleratio, red(p$depth_alleleratio))$x), depth)
  expect_equal(sort(10^ggplot2::layer_data(p$depth_alleleratio, layer_of(p$depth_alleleratio, "GeomLabel"))$x), depth)
  expect_equal(nrow(ggplot2::layer_data(p$order_alleleratio, red(p$order_alleleratio))), 4)
})

test_that("the JumbleHRD plot labels the fraction axis on the scale of the fraction", {
  tab <- compute_jumble_hrd(data.table::data.table(var_gain = 120, var_loss = 90, var_focal_gain = 20, var_focal_loss = 15))
  tab[, at_supplied_fraction := abs(fraction - 0.4) < 1e-9]
  p <- plot_jumble_hrd(tab)
  x <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$x
  b <- x$get_breaks(); ok <- is.finite(b)
  expect_equal(as.numeric(x$get_labels()[ok]), b[ok])
  vline <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomVline"), logical(1)))
  expect_equal(ggplot2::layer_data(p, vline)$xintercept, 0.4)
})

test_that("the JumbleHRD plot takes its allele panel from the SNP table and leaves it off without one", {
  td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
  if (td == "") td <- "inst/testdata/gene_panel"
  skip_if(!file.exists(file.path(td, "reference.RDS")), "Fixture not found")
  out <- tempfile(); dir.create(out)
  res <- suppressMessages(run_jumble(file.path(td, "samples", "test_sample_1.counts.RDS"), file.path(td, "reference.RDS"),
                                     output_dir = out, snp_vcf = file.path(td, "samples", "test_sample_1.vcf.gz"),
                                     annotation_mode = "none"))
  targets <- data.table::as.data.table(res$targets)
  snp_table <- data.table::fread(file.path(out, "test_sample_1.jumble_snps.csv"))
  tab <- compute_jumble_hrd(data.table::data.table(var_gain = 120, var_loss = 90, var_focal_gain = 20, var_focal_loss = 15))
  expected <- JumbleCNV:::prepare_snp_data(data.table::copy(snp_table), data.table::copy(targets))$maf
  expect_true(any(!is.na(expected)))
  with_snps <- suppressWarnings(plot_hrd_sweep(tab, targets, NULL, snp_table = snp_table))
  expect_length(with_snps$patches$plots, 1)
  expect_equal(with_snps$patches$plots[[1]]$layers[[1]]$data$maf, expected)
  without <- suppressWarnings(plot_hrd_sweep(tab, targets, NULL))
  expect_length(without$patches$plots, 0)
})

test_that("the plot's allele values per bin come from its heterozygous sites: the deepest site's ratio, the median major share", {
  # nine bins, each with three heterozygous sites (ratios 0.3, 0.6 and 0.9; the 0.6 site deepest) and one
  # homozygous site; bin 10 holds a heterozygous site under a deep loss of heterozygosity
  snp <- data.table::data.table(bin = c(rep(1:9, each = 4), 10L),
                                allele_ratio = c(rep(c(0.3, 0.6, 0.9, 0.995), 9), 0.995),
                                DP = c(rep(c(100, 120, 110, 130), 9), 100),
                                site_class = c(rep(c("het", "het", "het", "hom_alt"), 9), "het"))
  snp[, `:=`(AD = round(allele_ratio * DP), RD = DP - round(allele_ratio * DP))]
  out <- JumbleCNV:::prepare_snp_data(data.table::copy(snp), data.table::data.table(bin = 1:11))
  expect_equal(out$allele_ratio, c(rep(0.6, 9), 0.995, NA))
  expect_equal(out$DP, c(rep(120, 9), 100, NA))
  expect_equal(out$maf[1:9], rep(0.7, 9))           # median of 0.7, 0.6 and 0.9; the homozygous site is left out
  expect_true(is.na(out$maf[11]))
})
