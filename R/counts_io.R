# Counts-file contract: reading, checking and writing counts objects of every released shape.
#
# A counts object is the per-bin read count of one sample (see inst/schema/counts_schema.md). Files written by every
# released version stay readable and give identical results; nothing here changes a count.

COUNTS_SCHEMA_VERSION <- "1"
DEFAULT_COUNT_SOURCE <- "fragment_midpoint_inward"   # the kind of count generate_counts() writes
LEGACY_COUNT_SOURCE <- "fragment_midpoint"           # the kind of a file that names none
COUNT_SOURCES <- c(DEFAULT_COUNT_SOURCE, LEGACY_COUNT_SOURCE)   # the kinds count_fragment_midpoints() counts

#' Kind of count held by a counts object
#'
#' Counts files written before schema 1 carry no `count_source`; every one of them holds midpoint counts of all proper
#' read pairs, which is `"fragment_midpoint"`.
#' @param counts Counts object.
#' @return Character scalar.
#' @noRd
count_source_of <- function(counts) {
  if (is.null(counts$count_source)) LEGACY_COUNT_SOURCE else as.character(counts$count_source)
}

#' Kind of count a reference was built from
#' @param reference Reference object.
#' @return Character scalar.
#' @noRd
reference_count_source <- function(reference) {
  if (!is.null(reference$count_source)) return(as.character(reference$count_source))
  if (!is.null(reference$allcounts) && length(reference$allcounts) > 0) return(count_source_of(reference$allcounts[[1]]))
  LEGACY_COUNT_SOURCE
}

#' Stop when counts objects lack the count of fragments of up to 300 bp
#' @param counts_list List of counts objects.
#' @param what What the objects are, for the message.
#' @return `NULL`, invisibly.
#' @noRd
require_medium_counts <- function(counts_list, what) {
  n <- sum(vapply(counts_list, function(x) is.null(x$count_medium), logical(1)))
  if (n > 0) stop(sprintf("exclude_long_fragments: %d of %d %s hold no count of fragments of up to 300 bp (count_medium).",
                          n, length(counts_list), what), call. = FALSE)
  invisible(NULL)
}

chromosome_style_of <- function(ranges) {
  if (is.null(ranges) || length(ranges) == 0) return(NA_character_)
  if (any(startsWith(as.character(GenomeInfoDb::seqlevels(ranges)), "chr"))) "UCSC" else "Ensembl"
}

#' Digest of a bin definition
#'
#' The bin definition (chromosome, start, end of every bin, in order) identifies which counts files and references
#' belong together. The digest is the md5 of one line per bin, `chromosome<TAB>start<TAB>end` ended by a line
#' feed, as UTF-8 bytes, so it is the same on every platform. Computed with base R only.
#' @param ranges A `GRanges` of bins.
#' @return A 32-character md5 string.
#' @examples
#' bins <- GenomicRanges::GRanges("1", IRanges::IRanges(c(1, 201, 401), c(200, 400, 600)))
#' bin_definition_digest(bins)
#' @export
bin_definition_digest <- function(ranges) {
  md5_of_lines(paste(as.character(GenomicRanges::seqnames(ranges)), GenomicRanges::start(ranges),
                     GenomicRanges::end(ranges), sep = "\t"))
}

#' Check a counts object or file
#'
#' Reports the shape of a counts object (which released variant it resembles, fields present and missing, known
#' artefacts) and, when a reference is given, whether it can be used with that reference. Nothing is changed; see
#' [read_counts()] for the repairs it describes.
#'
#' @param x Path to a `.counts.RDS` or `.counts.tsv[.gz]` file, or a counts object.
#' @param reference Optional reference object or path to one.
#' @return An object of class `jumble_counts_check` (a list) with a print method.
#' @examples
#' td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
#' chk <- check_counts(file.path(td, "samples", "test_sample_1.counts.RDS"), file.path(td, "reference.RDS"))
#' chk$usable
#' chk
#' @export
check_counts <- function(x, reference = NULL) {
  counts <- if (is.character(x)) load_counts_file(x) else x
  if (is.character(reference)) reference <- readRDS(reference)
  if (!is.list(counts)) stop("counts must be a list or a path to a counts file.", call. = FALSE)

  required <- c("ranges", "count", "count_short")
  optional <- c("count_medium", "count_all", "flag", "genome", "bed", "target_bed_file", "input_bam_file",
                "chromlength", "date_count", "count_source", "counts_schema_version")
  present <- intersect(c(required, optional), names(counts)[!vapply(counts, is.null, logical(1))])
  missing_required <- required[vapply(required, function(f) is.null(counts[[f]]), logical(1))]

  issues <- character(); repairs <- character()
  if (length(missing_required)) issues <- c(issues, paste("missing required field(s):", paste(missing_required, collapse = ", ")))
  if (!is.null(counts$ranges) && !inherits(counts$ranges, "GRanges")) {
    issues <- c(issues, "ranges is not a GRanges")
    counts$ranges <- NULL
  }

  n_bins <- if (!is.null(counts$ranges)) length(counts$ranges) else NA_integer_
  if (!is.na(n_bins) && n_bins == 0) issues <- c(issues, "no bins")
  for (f in c("count", "count_short", "count_medium", "count_all")) {
    v <- counts[[f]]
    if (is.null(v)) next
    if (!is.na(n_bins) && length(v) != n_bins) issues <- c(issues, sprintf("%s has %d values for %d bins", f, length(v), n_bins))
    if (!is.numeric(v)) {
      issues <- c(issues, sprintf("%s is not numeric", f))
    } else {
      if (anyNA(v)) issues <- c(issues, sprintf("%s has %d missing value(s)", f, sum(is.na(v))))
      if (any(v < 0, na.rm = TRUE)) issues <- c(issues, sprintf("%s has %d negative value(s)", f, sum(v < 0, na.rm = TRUE)))
    }
  }

  schema <- if (!is.null(counts$counts_schema_version)) as.character(counts$counts_schema_version) else "legacy"
  variant <- if (schema != "legacy") paste0("schema ", schema) else if (is.null(counts$count_medium)) "legacy, before count_medium (two count windows)" else "legacy, 0.5 to 0.6 shape"
  if (!is.null(counts$count_all)) variant <- paste(variant, "with count_all")
  if (is.null(counts$count_source)) repairs <- c(repairs, sprintf("count_source absent: taken as '%s'", LEGACY_COUNT_SOURCE))
  if (is.null(counts$count_medium)) repairs <- c(repairs, "count_medium absent: count is used where count_medium would be")

  duplicates <- 0L; phantom <- 0L
  if (!is.null(counts$ranges) && n_bins > 0) {
    duplicates <- sum(duplicated(counts$ranges))
    sanitized <- suppressMessages(sanitize_legacy_counts(counts))
    phantom <- as.integer(n_bins - duplicates - length(sanitized$ranges))
    if (duplicates > 0) repairs <- c(repairs, sprintf("%d exact-duplicate bin(s) removed, first kept", duplicates))
    if (phantom > 0) repairs <- c(repairs, sprintf("%d phantom background bin(s) removed (strand-artefact grid)", phantom))
  }

  style <- chromosome_style_of(counts$ranges)
  ref <- list(given = !is.null(reference))
  if (!is.null(reference)) {
    ref$style <- chromosome_style_of(reference$ranges)
    ref$count_source <- reference_count_source(reference)
    kind <- count_source_of(counts)
    if (!identical(kind, ref$count_source))
      issues <- c(issues, paste0(
        sprintf("count_source '%s' differs from the reference's '%s'; kinds are never mixed", kind, ref$count_source),
        if (ref$count_source %in% COUNT_SOURCES) sprintf(" (count the BAM file with count_source = \"%s\", or build a reference from counts of kind '%s')", ref$count_source, kind)))
    if (!is.na(style) && !is.na(ref$style) && style != ref$style)
      repairs <- c(repairs, sprintf("chromosome names converted from %s to the reference's %s style", style, ref$style))
    if (!is.null(counts$ranges) && !is.null(reference$ranges)) {
      cr <- sanitized_or(counts)$ranges
      if (!is.na(style) && !is.na(ref$style) && style != ref$style) GenomeInfoDb::seqlevelsStyle(cr) <- ref$style
      ol <- suppressWarnings(GenomicRanges::findOverlaps(reference$ranges, cr, type = "equal"))
      ref$missing_bins <- length(reference$ranges) - length(unique(S4Vectors::queryHits(ol)))
      ref$reorder_needed <- !identical(cr, reference$ranges)
      if (ref$missing_bins > 0) issues <- c(issues, sprintf("%d reference bin(s) have no matching bin in the counts", ref$missing_bins))
      else if (ref$reorder_needed) repairs <- c(repairs, "bins reordered to the reference's order")
    }
  }

  structure(list(variant = variant, counts_schema_version = schema, count_source = count_source_of(counts),
                 n_bins = n_bins, chromosome_style = style, fields_present = present,
                 fields_missing = setdiff(c(required, optional), names(counts)), duplicate_bins = duplicates,
                 phantom_bins = phantom, reference = ref, repairs = repairs, issues = issues,
                 usable = length(issues) == 0),
            class = "jumble_counts_check")
}

sanitized_or <- function(counts) tryCatch(suppressMessages(sanitize_legacy_counts(counts)), error = function(e) counts)

#' @export
print.jumble_counts_check <- function(x, ...) {
  cat("Counts check:", x$variant, "\n")
  cat("  bins:", x$n_bins, " chromosome names:", x$chromosome_style, " count_source:", x$count_source, "\n")
  if (length(x$fields_missing)) cat("  fields absent:", paste(x$fields_missing, collapse = ", "), "\n")
  if (length(x$repairs)) cat("  repairs read_counts() applies:\n", paste0("    - ", x$repairs, "\n"), sep = "")
  if (length(x$issues)) cat("  issues:\n", paste0("    - ", x$issues, "\n"), sep = "") else cat("  usable:", x$usable, "\n")
  invisible(x)
}

load_counts_file <- function(path) {
  if (!file.exists(path)) stop("Counts file not found: ", path, call. = FALSE)
  if (grepl("\\.tsv(\\.gz)?$", path, ignore.case = TRUE)) read_counts_tsv(path) else readRDS(path)
}

#' Read a counts file of any released shape
#'
#' One entry point for counts written by any JumbleCNV version, as `.counts.RDS` or as the pipeline-neutral
#' `.counts.tsv[.gz]` format. Every historical variant is brought to the current shape without changing a count:
#' legacy artefacts are removed (exact-duplicate and phantom background bins), chromosome names are matched to the
#' reference's style, bins are reordered to the reference, `count_source` defaults to `"fragment_midpoint"`. Reading
#' stops if the counts' kind differs from the reference's, because kinds are never mixed.
#'
#' @param x Path to a counts file, or a counts object.
#' @param reference Optional reference object or path; when given, the counts are aligned to it.
#' @param quiet If `TRUE`, repairs are not reported as messages.
#' @return The counts object in current shape, with the [check_counts()] report as attribute `"check"`.
#' @examples
#' td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
#' counts <- read_counts(file.path(td, "samples", "test_sample_1.counts.RDS"), file.path(td, "reference.RDS"))
#' counts$count_source
#' attr(counts, "check")$variant
#' @export
read_counts <- function(x, reference = NULL, quiet = FALSE) {
  counts <- if (is.character(x)) load_counts_file(x) else x
  if (is.character(reference)) reference <- readRDS(reference)
  chk <- check_counts(counts, reference)
  if (!chk$usable) stop("Counts cannot be used: ", paste(chk$issues, collapse = "; "), call. = FALSE)
  if (!quiet && length(chk$repairs)) message("read_counts: ", paste(chk$repairs, collapse = "; "))

  if (is.null(counts$count_source)) counts$count_source <- LEGACY_COUNT_SOURCE
  if (is.null(counts$counts_schema_version)) counts$counts_schema_version <- "legacy"
  if (!is.null(reference) && !is.na(chk$chromosome_style) && !is.na(chk$reference$style) &&
      chk$chromosome_style != chk$reference$style) {
    GenomeInfoDb::seqlevelsStyle(counts$ranges) <- chk$reference$style
    if (!is.null(counts$chromlength)) {
      nm <- names(counts$chromlength)
      names(counts$chromlength) <- if (chk$reference$style == "UCSC") ifelse(startsWith(nm, "chr"), nm, paste0("chr", nm)) else sub("^chr", "", nm)
    }
  }
  counts <- suppressMessages(sanitize_legacy_counts(counts))
  if (!is.null(reference)) counts <- suppressMessages(reorder_counts_to_reference(counts, reference))
  attr(counts, "check") <- chk
  counts
}

#' Write a counts object in the pipeline-neutral TSV format
#'
#' A bgzip- or gzip-compressible tab-separated file: `#key=value` header lines (schema, count_source, genome, flag,
#' chromosome lengths, bin-definition digest, the target BED rows), then one row per bin with `chromosome`, `start`,
#' `end`, `count`, `count_short` and, when present, `count_medium`. Readable by [read_counts()].
#' Compressed with gzip when `path` ends in `.gz`.
#'
#' @param counts Counts object.
#' @param path Output path, `.counts.tsv` or `.counts.tsv.gz`.
#' @return `path`, invisibly.
#' @examples
#' td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
#' counts <- readRDS(file.path(td, "samples", "test_sample_1.counts.RDS"))
#' out <- write_counts_tsv(counts, tempfile(fileext = ".counts.tsv.gz"))
#' readLines(out, n = 3)
#' @export
write_counts_tsv <- function(counts, path) {
  if (is.null(counts$ranges) || is.null(counts$count)) stop("counts needs ranges and count.", call. = FALSE)
  chk <- check_counts(counts)
  if (!chk$usable) stop("Counts cannot be written: ", paste(chk$issues, collapse = "; "), call. = FALSE)
  hdr <- c(
    "#jumble_counts_tsv=1",
    paste0("#counts_schema_version=", if (is.null(counts$counts_schema_version)) COUNTS_SCHEMA_VERSION else counts$counts_schema_version),
    paste0("#count_source=", count_source_of(counts)),
    paste0("#genome=", if (is.null(counts$genome)) "" else counts$genome),
    paste0("#flag=", if (is.null(counts$flag)) "" else counts$flag),
    paste0("#target_bed_file=", if (is.null(counts$target_bed_file)) "" else basename(counts$target_bed_file)),
    paste0("#input_bam_file=", if (is.null(counts$input_bam_file)) "" else basename(counts$input_bam_file)),
    paste0("#chromlength=", if (is.null(counts$chromlength)) "" else paste(names(counts$chromlength), as.integer(counts$chromlength), sep = ":", collapse = ",")),
    paste0("#bin_definition_md5=", bin_definition_digest(counts$ranges))
  )
  if (!is.null(counts$bed) && nrow(counts$bed) > 0) {
    b <- data.table::as.data.table(counts$bed)
    nm <- if ("bed_name" %in% names(b)) b$bed_name else ""
    hdr <- c(hdr, paste0("#target=", b$chromosome, "\t", b$start, "\t", b$end, "\t", nm))
  }
  tab <- data.table::data.table(chromosome = as.character(GenomicRanges::seqnames(counts$ranges)),
                                start = GenomicRanges::start(counts$ranges), end = GenomicRanges::end(counts$ranges),
                                count = counts$count, count_short = counts$count_short)
  if (!is.null(counts$count_medium)) tab[, count_medium := counts$count_medium]
  if (!is.null(counts$count_all)) tab[, count_all := counts$count_all]
  body <- c(paste(names(tab), collapse = "\t"), do.call(paste, c(unname(as.list(tab)), sep = "\t")))
  con <- if (grepl("\\.gz$", path)) gzfile(path, "w") else file(path, "w")
  on.exit(close(con))
  writeLines(c(hdr, body), con)
  invisible(path)
}

#' Read the pipeline-neutral TSV counts format
#' @param path Path to a `.counts.tsv` or `.counts.tsv.gz` file written by [write_counts_tsv()] or another tool.
#' @return A counts object.
#' @noRd
read_counts_tsv <- function(path) {
  lines <- readLines(path)
  hdr <- lines[startsWith(lines, "#")]
  kv <- hdr[!startsWith(hdr, "#target=")]
  keys <- sub("^#([^=]+)=.*$", "\\1", kv); vals <- sub("^#[^=]+=", "", kv); names(vals) <- keys
  if (!identical(unname(vals["jumble_counts_tsv"]), "1")) stop("Not a JumbleCNV counts TSV (missing #jumble_counts_tsv=1).", call. = FALSE)
  tab <- data.table::fread(text = lines[!startsWith(lines, "#")], sep = "\t", header = TRUE)
  ranges <- GenomicRanges::GRanges(as.character(tab$chromosome), IRanges::IRanges(tab$start, tab$end))
  empty_to_null <- function(v) if (is.na(v) || v == "") NULL else unname(v)
  counts <- list(
    input_bam_file = empty_to_null(vals["input_bam_file"]),
    target_bed_file = empty_to_null(vals["target_bed_file"]),
    date_count = NULL, bed = NULL, ranges = ranges, chromlength = NULL,
    genome = empty_to_null(vals["genome"]),
    flag = if (is.null(empty_to_null(vals["flag"]))) NULL else as.integer(vals["flag"]),
    count = tab$count, count_short = tab$count_short,
    count_medium = if ("count_medium" %in% names(tab)) tab$count_medium else NULL,
    count_source = if (is.null(empty_to_null(vals["count_source"]))) LEGACY_COUNT_SOURCE else unname(vals["count_source"]),
    counts_schema_version = if (is.null(empty_to_null(vals["counts_schema_version"]))) COUNTS_SCHEMA_VERSION else unname(vals["counts_schema_version"])
  )
  if ("count_all" %in% names(tab)) counts$count_all <- tab$count_all
  cl <- empty_to_null(vals["chromlength"])
  if (!is.null(cl)) {
    parts <- strsplit(strsplit(cl, ",")[[1]], ":")
    counts$chromlength <- stats::setNames(as.integer(vapply(parts, `[`, "", 2)), vapply(parts, `[`, "", 1))
  }
  tgt <- hdr[startsWith(hdr, "#target=")]
  if (length(tgt)) {
    f <- data.table::fread(text = sub("^#target=", "", tgt), sep = "\t", header = FALSE, fill = TRUE)
    counts$bed <- data.table::data.table(target = seq_len(nrow(f)), bed_name = if (ncol(f) >= 4) as.character(f[[4]]) else "",
                                         chromosome = as.character(f[[1]]), start = f[[2]], end = f[[3]])
    counts$bed[is.na(bed_name), bed_name := ""]
  }
  counts[!vapply(counts, is.null, logical(1))]
}
