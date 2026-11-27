#' Results as GRanges
#'
#' The segments or the bins of a run as a \code{GRanges}, with the other columns as metadata columns.
#'
#' @param results The list returned by \code{\link{run_jumble}}, or its \code{segments} or \code{targets} table.
#' @param what \code{"segments"} or \code{"targets"} (the bins).
#' @return A \code{GRanges}. A segment spans from the start of its first bin to the end of its last; the bin
#'   indices that the segments table holds in \code{start} and \code{end} are kept as \code{first_bin} and
#'   \code{last_bin}.
#' @examples
#' testdata_dir <- system.file("testdata", "gene_panel", package = "JumbleCNV")
#' results <- run_jumble(
#'   bam_file = file.path(testdata_dir, "samples", "test_sample_1.counts.RDS"),
#'   reference_file = file.path(testdata_dir, "reference.RDS"),
#'   output_dir = tempfile("jumble-example-"),
#'   annotation_mode = "none"
#' )
#' jumble_granges(results, "segments")
#' @export
jumble_granges <- function(results, what = c("segments", "targets")) {
  what <- match.arg(what)
  x <- if (is.data.frame(results)) results else results[[what]]
  if (is.null(x)) stop("No ", what, " table in results.")
  x <- data.table::as.data.table(x)
  if (what == "segments") {
    data.table::setnames(x, c("start", "end"), c("first_bin", "last_bin"))
    start_field <- "start_pos"
    end_field <- "end_pos"
  } else {
    drop <- intersect(c("seqnames", "width", "strand"), names(x))
    if (length(drop)) x[, (drop) := NULL]
    start_field <- "start"
    end_field <- "end"
  }
  GenomicRanges::makeGRangesFromDataFrame(x, keep.extra.columns = TRUE, seqnames.field = "chromosome",
                                          start.field = start_field, end.field = end_field)
}
