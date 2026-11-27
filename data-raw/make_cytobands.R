# The cytogenetic band tables inst/extdata/cytoband_hg19.rds and cytoband_hg38.rds, from the UCSC Genome Browser
# cytoBand tables (inst/COPYRIGHTS): chromosomes 1 to 22, X and Y, names without the chr prefix, ordered by chromosome
# and start. Run from the package root; the downloads are kept in data-raw/cache/. An optional argument writes to
# another directory:
#   Rscript data-raw/make_cytobands.R [output directory]

suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[1] else file.path("inst", "extdata")
chromosomes <- c(as.character(1:22), "X", "Y")

for (build in c("hg19", "hg38")) {
  src <- file.path("data-raw", "cache", paste0("ucsc_cytoband_", build), "cytoBand.txt.gz")
  if (!file.exists(src)) {
    dir.create(dirname(src), recursive = TRUE, showWarnings = FALSE)
    download.file(sprintf("https://hgdownload.soe.ucsc.edu/goldenPath/%s/database/cytoBand.txt.gz", build), src, mode = "wb")
  }
  bands <- fread(src, header = FALSE, col.names = c("chromosome", "start", "end", "name", "gieStain"))
  bands <- bands[chromosome %in% paste0("chr", chromosomes)][, chromosome := sub("^chr", "", chromosome)]
  bands <- bands[order(match(chromosome, chromosomes), start)]
  saveRDS(bands, file.path(out_dir, paste0("cytoband_", build, ".rds")))
}
