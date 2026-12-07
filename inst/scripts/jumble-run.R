#!/usr/bin/env Rscript
# JumbleCNV Run - Command-line wrapper for run_jumble()
# Usage: Rscript jumble-run.R -r <reference_file> -b <input_bam_file> -o <output_dir>

suppressPackageStartupMessages(library(optparse))
suppressPackageStartupMessages(library(JumbleCNV))

# Define command-line options
option_list <- list(
    make_option(c("-r", "--reference"),
        type = "character", default = NULL,
        help = "Reference file (required)", metavar = "FILE"
    ),
    make_option(c("-b", "--bam"),
        type = "character", default = NULL,
        help = "Input BAM, .counts.RDS, .counts.tsv or .counts.tsv.gz file (required)", metavar = "FILE"
    ),
    make_option(c("-v", "--vcf"),
        type = "character", default = NULL,
        help = "VCF file for SNP analysis (optional)", metavar = "FILE"
    ),
    make_option(c("-s", "--somatic"),
        type = "character", default = NULL,
        help = "Somatic VCF file for the somatic overlay and counts (optional)", metavar = "FILE"
    ),
    make_option(c("-o", "--output"),
        type = "character", default = NULL,
        help = "Output directory [default: current directory]", metavar = "DIR"
    ),
    make_option(c("-m", "--model"),
        type = "character", default = NULL,
        help = "Model file for the hrd slot, applied to the copy-number features (optional)", metavar = "FILE"
    ),
    make_option(c("-a", "--alpha"),
        type = "double", default = NULL,
        help = "Accepted but not applied: segmentation uses alpha 0.01 for panels and 1e-5 for WGS", metavar = "N"
    ),
    make_option(c("-c", "--correction"),
        type = "character", default = "optim",
        help = "Correction method to use: 'optim' (L1+TV, default) or 'rlm' (Robust LM)", metavar = "METHOD"
    ),
    make_option("--exclude-long-fragments",
        action = "store_true", default = FALSE,
        help = "Use fragments of up to 300 bp as the depth signal. Without it, the reference's own setting applies."
    ),
    make_option("--vcf-sample",
        type = "character", default = NULL,
        help = "Exact name of the tumor's column in the SNP VCF (optional)", metavar = "NAME"
    ),
    make_option("--short-fragment-track",
        action = "store_true", default = FALSE,
        help = "Also normalize the short-fragment count (≤150bp) into log2_short. Research option, off by default."
    ),
    make_option(c("-p", "--prefix"),
        type = "character", default = NULL,
        help = "Prefix for the output file names [default: the input file's base name without .counts.RDS, .counts.tsv or .counts.tsv.gz and then without .bam]", metavar = "STR"
    ),
    make_option("--gene-list",
        type = "character", default = NULL,
        help = "Gene list (tab- or comma-separated; see ?run_jumble) whose genes are labeled (optional)", metavar = "FILE"
    ),
    make_option("--hotspot-list",
        type = "character", default = NULL,
        help = "Hotspot list (tab- or comma-separated; see ?run_jumble) whose variants are flagged (optional)", metavar = "FILE"
    ),
    make_option(c("-V", "--version"),
        action = "store_true", default = FALSE,
        help = "Print the JumbleCNV version and exit"
    )
)

opt_parser <- OptionParser(
    usage = "Usage: %prog [options]",
    option_list = option_list,
    description = "\nRun Jumble copy number analysis.\n\nExamples:\n  Rscript jumble-run.R -r reference.RDS -b sample.bam -c optim -o output/\n  Rscript jumble-run.R -r reference.RDS -b sample.counts.RDS -v sample.vcf.gz"
)

opt <- parse_args(opt_parser)

if (isTRUE(opt$version)) {
    cat("JumbleCNV ", as.character(utils::packageVersion("JumbleCNV")), "\n", sep = "")
    quit(save = "no", status = 0)
}

# Validate inputs
if (is.null(opt$reference)) {
    stop("Reference file (--reference) is required")
}

if (is.null(opt$bam)) {
    stop("Input BAM or counts file (--bam) is required")
}

if (!file.exists(opt$reference)) {
    stop("Reference file not found: ", opt$reference)
}

if (!file.exists(opt$bam)) {
    stop("Input file not found: ", opt$bam)
}

if (!is.null(opt$vcf) && !file.exists(opt$vcf)) {
    stop("VCF file not found: ", opt$vcf)
}

if (!is.null(opt$somatic) && !file.exists(opt$somatic)) {
    stop("Somatic VCF file not found: ", opt$somatic)
}

if (!is.null(opt$model) && !file.exists(opt$model)) {
    warning("HRD Model file not found: ", opt$model)
}

# Set output directory
output_dir <- if (!is.null(opt$output)) opt$output else getwd()
if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
}

cat("Jumble Copy Number Analysis\n")
cat("===========================\n\n")
cat("Reference:", opt$reference, "\n")
cat("Input:", opt$bam, "\n")
if (!is.null(opt$vcf)) {
    cat("VCF:", opt$vcf, "\n")
}
if (!is.null(opt$somatic)) {
    cat("Somatic VCF:", opt$somatic, "\n")
}
if (!is.null(opt$model)) {
    cat("Model:", opt$model, "\n")
}
if (!is.null(opt[["gene-list"]])) {
    cat("Gene list:", opt[["gene-list"]], "\n")
}
if (!is.null(opt[["hotspot-list"]])) {
    cat("Hotspot list:", opt[["hotspot-list"]], "\n")
}
cat("Output:", output_dir, "\n")
cat("Correction:", opt$correction, "\n")
if (isTRUE(opt[["exclude-long-fragments"]])) {
    cat("Fragment length filter: excluding >300bp\n")
}
cat("\n")

if (!is.null(opt$alpha)) {
    warning("--alpha is not applied: segmentation uses alpha 0.01 for panels and 1e-5 for WGS.", call. = FALSE)
}

# Run Jumble
started <- Sys.time()
result <- run_jumble(
    bam_file = opt$bam,
    reference_file = opt$reference,
    output_dir = output_dir,
    snp_vcf = opt$vcf,
    somatic_vcf = opt$somatic,
    correction = opt$correction,
    hrd_model_file = opt$model,
    exclude_long_fragments = if (isTRUE(opt[["exclude-long-fragments"]])) TRUE else NULL,
    short_fragment_track = isTRUE(opt[["short-fragment-track"]]),
    vcf_sample = opt[["vcf-sample"]],
    prefix = opt$prefix,
    gene_list = opt[["gene-list"]],
    hotspot_list = opt[["hotspot-list"]]
)

cat("\n✓ Analysis complete\n")
cat("  - Segments:", nrow(result$segments), "\n")
cat("  - X chromosome segments:", sum(result$segments$chromosome == "X", na.rm = TRUE), "\n")

# List output files
output_pattern <- paste0(result$manifest$value[result$manifest$item == "sample"], ".")
output_files <- list.files(output_dir, full.names = FALSE)
output_files <- output_files[startsWith(output_files, output_pattern) &
                             file.mtime(file.path(output_dir, output_files)) >= started - 1]
cat("\nOutput files:\n")
for (f in output_files) {
    cat("  -", f, "\n")
}

cat("\nDone.\n")
