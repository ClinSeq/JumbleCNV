#' Count Fragment Midpoints in Bins
#'
#' The counter behind every Jumble counts file (see `inst/schema/counts_schema.md`). One pass over the BAM counts, for
#' each bin and each template-length window, the read pairs whose fragment midpoint falls in the bin. Which records
#' stand for a fragment depends on `count_source`:
#'
#' * `"fragment_midpoint_inward"`: a first-in-pair record (bit 64) that is not secondary or supplementary, whose read
#'   and mate are mapped to the same chromosome, on opposite strands and facing each other (a forward-strand record
#'   with positive `tlen`, a reverse-strand record with negative `tlen`). The aligner's proper-pair bit is not read
#'   and no flag mask is applied; a `flag_mask` given gives a warning.
#' * `"fragment_midpoint"`: a record whose flag has both the proper-pair bit (2) and the first-in-pair bit (64). It
#'   is dropped when all bits of `flag_mask` are set in its flag (a mask of 2816 therefore drops a record only when
#'   it is at once secondary, QC-failed and supplementary).
#'
#' Counts of the two kinds are not interchangeable. Under both, the mate's record is never consulted and a record is
#' dropped when its mapping quality is below `mapq` (255, "unavailable", passes). The remaining rules:
#'
#' * The template length `tlen` is taken as its absolute value and must satisfy `lo <= |tlen| <= hi` for a window
#'   `c(lo, hi)`; the window for `count` is `c(0, 1000)`.
#' * The fragment starts at the record's leftmost aligned position for a forward-strand record, and at
#'   `alignment end - |tlen| + 1` for a reverse-strand record (alignment end from the CIGAR reference span).
#' * The midpoint is `start + floor(|tlen| / 2)`, moved one base to the left for a reverse-strand record with even
#'   `|tlen|`. A fragment is counted
#'   in every bin containing its midpoint, whether or not the read itself overlaps the bin.
#'
#' @param bam_file Path to an indexed BAM file.
#' @param ranges `GRanges` of bins; counts are returned in this order. Every sequence name must be present in the BAM
#'   header.
#' @param tlen_windows List of `c(lo, hi)` template-length windows (inclusive) with unique, non-empty names; each
#'   bound finite, `lo <= hi`.
#' @param mapq Minimum mapping quality of the first-in-pair record.
#' @param flag_mask Flag bits that, all set together, exclude a record (`"fragment_midpoint"` only; `NULL` gives
#'   2816).
#' @param yield_size Records read per chunk.
#' @param count_source Which records stand for a fragment: `"fragment_midpoint_inward"` (default) or
#'   `"fragment_midpoint"`.
#' @return A named list with one integer vector per window, each parallel to `ranges`.
#' @importFrom Rsamtools BamFile ScanBamParam scanBamFlag scanBam scanBamHeader yieldSize<-
#' @importFrom GenomicRanges GRanges findOverlaps seqnames
#' @importFrom IRanges IRanges
#' @importFrom S4Vectors queryHits subjectHits
#' @examples
#' bam <- system.file("extdata", "test_sample.bam", package = "JumbleCNV")
#' bed <- system.file("testdata", "gene_panel", "synthetic_panel.bed", package = "JumbleCNV")
#' counts <- generate_counts(bam, target_bed = bed)
#' direct <- count_fragment_midpoints(bam, counts$ranges)
#' identical(direct$count, counts$count)
#' head(direct$count_short)
#' @export
count_fragment_midpoints <- function(bam_file, ranges,
                                     tlen_windows = list(count = c(0, 1000), count_short = c(0, 150), count_medium = c(0, 300)),
                                     mapq = 20, flag_mask = NULL, yield_size = 1e6,
                                     count_source = c("fragment_midpoint_inward", "fragment_midpoint")) {
  count_source <- match.arg(count_source)
  inward <- count_source == "fragment_midpoint_inward"
  if (inward && !is.null(flag_mask)) {
    warning("flag_mask is not applied to counts of kind 'fragment_midpoint_inward'.", call. = FALSE)
  }
  if (is.null(flag_mask)) flag_mask <- 2816
  if (!file.exists(bam_file)) stop("BAM file not found: ", bam_file)
  header_targets <- names(Rsamtools::scanBamHeader(bam_file)[[1]]$targets)
  missing <- setdiff(unique(as.character(GenomicRanges::seqnames(ranges))), header_targets)
  if (length(missing) > 0) stop("chromosome ", missing[1], " not present in the bam file")
  wn <- names(tlen_windows)
  if (!is.list(tlen_windows) || length(tlen_windows) == 0 || is.null(wn) || any(is.na(wn) | !nzchar(wn)) || anyDuplicated(wn)) {
    stop("tlen_windows must be a list of windows with unique, non-empty names.", call. = FALSE)
  }
  ok <- vapply(tlen_windows, function(w) is.numeric(w) && length(w) == 2 && all(is.finite(w)) && w[1] <= w[2], logical(1))
  if (!all(ok)) stop("Each tlen_windows entry must be two finite numbers, the lower first: ", paste(wn[!ok], collapse = ", "),
                     call. = FALSE)

  counts <- lapply(tlen_windows, function(w) integer(length(ranges)))
  bins_chr <- as.character(GenomicRanges::seqnames(ranges))

  bf <- Rsamtools::BamFile(bam_file, yieldSize = yield_size)
  flag_filter <- if (inward) {
    Rsamtools::scanBamFlag(isPaired = TRUE, isFirstMateRead = TRUE, isUnmappedQuery = FALSE, hasUnmappedMate = FALSE)
  } else {
    Rsamtools::scanBamFlag(isProperPair = TRUE, isFirstMateRead = TRUE)
  }
  param <- Rsamtools::ScanBamParam(flag = flag_filter,
                                   what = c("flag", "strand", "pos", "cigar", "isize", "mapq", "rname", if (inward) "mrnm"))
  open(bf)
  on.exit(close(bf), add = TRUE)
  repeat {
    chunk <- Rsamtools::scanBam(bf, param = param)[[1]]
    if (length(chunk$pos) == 0) break
    chunk$isize[is.na(chunk$isize)] <- 0L   # Rsamtools reports NA for a mate-unmapped record; the SAM TLEN is 0
    keep <- !is.na(chunk$pos) & !is.na(chunk$mapq) & chunk$mapq >= mapq & as.character(chunk$rname) %in% bins_chr
    if (inward) {
      reverse <- as.character(chunk$strand) == "-"
      mate_reverse <- bitwAnd(chunk$flag, 32L) != 0L
      keep <- keep & bitwAnd(chunk$flag, 2304L) == 0L &                       # not secondary (256), not supplementary (2048)
        !is.na(chunk$mrnm) & as.character(chunk$mrnm) == as.character(chunk$rname) & reverse != mate_reverse &
        ((!reverse & chunk$isize > 0L) | (reverse & chunk$isize < 0L))
    } else {
      keep <- keep & bitwAnd(chunk$flag, flag_mask) != flag_mask
    }
    if (!any(keep)) next
    tlen <- abs(chunk$isize[keep])
    rev <- as.character(chunk$strand[keep]) == "-"
    start <- chunk$pos[keep]
    if (any(rev)) {
      aln_end <- start[rev] + cigar_reference_width(chunk$cigar[keep][rev]) - 1L
      start[rev] <- aln_end - tlen[rev] + 1L
    }
    mid <- start + tlen %/% 2L
    mid[rev & tlen %% 2L == 0L] <- mid[rev & tlen %% 2L == 0L] - 1L
    mids <- GenomicRanges::GRanges(factor(as.character(chunk$rname[keep]), levels = GenomeInfoDb::seqlevels(ranges)),
                                   IRanges::IRanges(mid, mid))
    hits <- GenomicRanges::findOverlaps(mids, ranges)
    q <- S4Vectors::queryHits(hits); s <- S4Vectors::subjectHits(hits)
    for (w in names(tlen_windows)) {
      lo <- tlen_windows[[w]][1]; hi <- tlen_windows[[w]][2]
      in_window <- tlen[q] >= lo & tlen[q] <= hi
      if (any(in_window)) {
        tab <- tabulate(s[in_window], nbins = length(ranges))
        counts[[w]] <- counts[[w]] + tab
      }
    }
  }
  counts
}

#' Reference Width of CIGAR Strings
#'
#' The number of reference bases an alignment spans: the sum of the lengths of the operations M, D, N, = and X.
#'
#' @param cigar Character vector of CIGAR strings.
#' @return Integer vector parallel to `cigar`; `NA` for `"*"` (no alignment).
#' @noRd
cigar_reference_width <- function(cigar) {
  u <- unique(as.character(cigar))
  lengths <- regmatches(u, gregexpr("[0-9]+(?=[MDN=X])", u, perl = TRUE))
  width <- vapply(lengths, function(x) sum(as.integer(x)), integer(1))
  width[u == "*"] <- NA_integer_
  width[match(as.character(cigar), u)]
}
