# Builders for small probe BAMs used by the counting tests. Reads are synthetic SAM records on chromosomes "1" and
# "2" with hg19 lengths; nothing is derived from any sample.

probe_chrom_lengths <- c("1" = 249250621, "2" = 243199373)

sam_record <- function(name, flag, pos, mapq = 60, cigar = "100M", pnext = 0, tlen = 0, chrom = "1", seqlen = NULL,
                       rnext = NULL) {
  if (is.null(seqlen)) seqlen <- sum(as.integer(regmatches(cigar, gregexpr("[0-9]+(?=[MIS=X])", cigar, perl = TRUE))[[1]]))
  if (is.null(rnext)) rnext <- if (pnext > 0) "=" else "*"
  sprintf("%s\t%d\t%s\t%d\t%d\t%s\t%s\t%d\t%d\t%s\t*", name, flag, chrom, pos, mapq, cigar, rnext, pnext, tlen, strrep("A", seqlen))
}

# a proper pair with its forward read at `p` and template length `tlen`; `first` says which read carries bit 64
sam_pair <- function(name, p, tlen, first = c("fwd", "rev"), mapq1 = 60, mapq2 = 60, add1 = 0, add2 = 0, chrom = "1") {
  first <- match.arg(first)
  q <- p + tlen - 100
  if (first == "fwd") c(sam_record(name, 99 + add1, p, mapq1, pnext = q, tlen = tlen, chrom = chrom),
                        sam_record(name, 147 + add2, q, mapq2, pnext = p, tlen = -tlen, chrom = chrom))
  else c(sam_record(name, 163 + add2, p, mapq2, pnext = q, tlen = tlen, chrom = chrom),
         sam_record(name, 83 + add1, q, mapq1, pnext = p, tlen = -tlen, chrom = chrom))
}

write_probe_bam <- function(records, dir = tempfile("probe_bam_"), chrom_prefix = "") {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  sam <- file.path(dir, "probe.sam")
  if (nzchar(chrom_prefix)) records <- sub("^([^\t]*\t[^\t]*\t)", paste0("\\1", chrom_prefix), records)
  writeLines(c("@HD\tVN:1.6\tSO:unsorted",
               sprintf("@SQ\tSN:%s%s\tLN:%d", chrom_prefix, names(probe_chrom_lengths), probe_chrom_lengths), records), sam)
  Rsamtools::asBam(sam, file.path(dir, "probe"), overwrite = TRUE, indexDestination = TRUE)
}

# a random BAM exercising orientation, outies, template lengths at the window bounds, CIGAR shapes, flag bits,
# mapping qualities, improper and unpaired records
random_probe_records <- function(n_pairs, seed) {
  set.seed(seed)
  cigars <- c("100M", "50M50S", "30S70M", "40M20D60M", "45M10I45M", "100M", "100M")
  out <- character(0)
  for (i in seq_len(n_pairs)) {
    chrom <- sample(c("1", "2"), 1)
    p <- sample.int(200000, 1) + 1000
    tlen <- switch(sample.int(4, 1), sample(50:400, 1), sample(900:1100, 1), sample(c(150, 151, 300, 301, 1000, 1001, 0, 1, 2), 1), sample(2:1000, 1))
    first <- sample(c("fwd", "rev"), 1)
    mapq1 <- sample(c(0, 19, 20, 21, 60, 255), 1, prob = c(1, 1, 1, 1, 6, 1))
    add1 <- sum(sample(c(512, 1024, 256, 2048), 1) * (stats::runif(1) < 0.3)) + if (stats::runif(1) < 0.03) 2816 else 0
    add1 <- bitwOr(as.integer(add1), 0L)
    add2 <- if (stats::runif(1) < 0.2) 1024 else 0
    cig1 <- sample(cigars, 1)
    kind <- stats::runif(1)
    if (kind < 0.04) {                                   # not a proper pair
      out <- c(out, sam_record(paste0("r", i), 97, p, mapq1, pnext = p + 200, tlen = 200, chrom = chrom),
               sam_record(paste0("r", i), 145, p + 200, 60, pnext = p, tlen = -200, chrom = chrom))
    } else if (kind < 0.07) {                            # unpaired
      out <- c(out, sam_record(paste0("r", i), 0, p, mapq1, cigar = cig1, chrom = chrom))
    } else if (kind < 0.15) {                            # outie: forward first read with negative tlen
      out <- c(out, sam_record(paste0("r", i), 99 + add1, p, mapq1, cigar = cig1, pnext = max(1, p - tlen + 100), tlen = -tlen, chrom = chrom),
               sam_record(paste0("r", i), 147 + add2, max(1, p - tlen + 100), 60, pnext = p, tlen = tlen, chrom = chrom))
    } else if (kind < 0.23) {                            # reverse first read with positive tlen
      out <- c(out, sam_record(paste0("r", i), 83 + add1, p, mapq1, cigar = cig1, pnext = p + 50, tlen = tlen, chrom = chrom),
               sam_record(paste0("r", i), 163 + add2, p + 50, 60, pnext = p, tlen = -tlen, chrom = chrom))
    } else {
      recs <- sam_pair(paste0("r", i), p, tlen, first, mapq1 = mapq1, add1 = add1, add2 = add2, chrom = chrom)
      if (first == "fwd") recs[1] <- sam_record(paste0("r", i), 99 + add1, p, mapq1, cigar = cig1, pnext = p + tlen - 100, tlen = tlen, chrom = chrom)
      else recs[2] <- sam_record(paste0("r", i), 83 + add1, p + tlen - 100, mapq1, cigar = cig1, pnext = p, tlen = -tlen, chrom = chrom)
      out <- c(out, recs)
    }
  }
  out
}

# bins: adjacent 200 bp runs, 1 kb bins, a few overlapping and one unsorted block
random_probe_bins <- function(seed) {
  set.seed(seed)
  starts <- sort(sample(seq(1001, 200000, by = 2000), 60))
  small <- unlist(lapply(starts[1:40], function(s) s + 200 * (0:4)))
  chrom <- c(rep("1", length(small)), rep("2", length(small)), rep("1", 20), rep("2", 10), rep("1", 5))
  st <- c(small, small + 7, starts[41:60], starts[41:50] + 500, small[1:5] + 100)
  en <- c(small + 199, small + 206, starts[41:60] + 999, starts[41:50] + 1499, small[1:5] + 299)  # last five overlap the first run
  gr <- GenomicRanges::GRanges(chrom, IRanges::IRanges(st, en))
  gr[sample.int(length(gr))]
}
