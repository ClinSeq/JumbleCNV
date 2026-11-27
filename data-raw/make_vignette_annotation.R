# The gene annotation the vignette builds its reference with, inst/extdata/gene_annotation_hg19_chr1_chr2.rds:
# Ensembl GRCh37 protein-coding genes and their exons on chromosomes 1 and 2 (the chromosomes of the fixture BAM), in
# the format build_reference() reads as annotation_source. Run from the package
# root; Ensembl is queried through biomaRt unless make_synthetic_fixtures.R left its genome-wide annotation in
# data-raw/cache/:
#   Rscript data-raw/make_vignette_annotation.R

suppressPackageStartupMessages({
  library(data.table)
  devtools::load_all(".", quiet = TRUE)
})

cache <- "data-raw/cache/gene_annotation_hg19.RDS"
annot <- if (file.exists(cache)) readRDS(cache) else generate_gene_annotation(genome = "hg19")
keep <- c("1", "2")
allgenes <- annot$allgenes[`Chromosome/scaffold name` %in% keep]
out <- list(allgenes = allgenes,
            allexons = unique(annot$allexons[`Chromosome/scaffold name` %in% keep]),
            annotation_version = annot$annotation_version)
saveRDS(out, "inst/extdata/gene_annotation_hg19_chr1_chr2.rds", compress = "xz")
