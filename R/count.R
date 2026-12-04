#' Generate Read Counts from BAM File
#'
#' Counts reads in target bins (or WGS bins) from a BAM file.
#'
#' @param bam_file Path to the input BAM file.
#' @param target_bed Target regions: the path to a BED file, or a \code{GRanges} (1-based, as
#'   \code{rtracklayer::import()} reads a BED file; a \code{name} metadata column is kept as the target name). If
#'   NULL, WGS mode is used.
#' @param wgs_bin_size Bin size for WGS mode (default: 10000).
#' @param count_source Which records stand for a fragment: \code{"fragment_midpoint_inward"} (default; pairs whose
#'   reads face each other on one chromosome) or \code{"fragment_midpoint"} (pairs the aligner flagged as proper).
#'   See \code{\link{count_fragment_midpoints}}. A reference is built from counts of one kind, and counts are run
#'   against a reference of their own kind.
#'
#' @return A list containing counts, ranges, and metadata.
#' @importFrom Rsamtools BamFile
#' @importFrom GenomeInfoDb seqinfo seqnames seqlevelsStyle<-
#' @importFrom GenomicRanges sort
#' @importFrom GenomeInfoDb seqlengths
#' @examples
#' bam_file <- system.file("extdata", "test_sample.bam", package = "JumbleCNV")
#' if (nzchar(bam_file)) {
#'   counts <- generate_counts(bam_file, wgs_bin_size = 1000000)
#'   names(counts)
#' }
#' @export
generate_counts <- function(bam_file, target_bed = NULL, wgs_bin_size = 10000,
                            count_source = c("fragment_midpoint_inward", "fragment_midpoint")) {
  count_source <- match.arg(count_source)
  
  # 1. Validation and Setup
  if (!file.exists(bam_file)) stop("BAM file not found: ", bam_file)
  
  # Get chromosome lengths and style from BAM
  bam_info <- get_bam_info(bam_file)
  chromlength <- bam_info$chromlength
  bam_is_ucsc <- bam_info$is_ucsc
  
  # 2. Define Ranges
  if (!is.null(target_bed)) {
    # --- Targeted Mode ---
    if (inherits(target_bed, "GRanges")) {
      raw_targets <- targets_from_granges(target_bed)
      target_bed <- "GRanges"
    } else {
      if (!file.exists(target_bed)) stop("Target BED file not found: ", target_bed)
      raw_targets <- load_target_bed(target_bed)
    }
    
    # Generate Bins
    target_ranges <- create_target_bins(raw_targets)
    check_bins_within_chromosomes(target_ranges, bam_info$header_length)
    bg_ranges <- create_background_bins(raw_targets, chromlength)
    
    # Combine and Sort
    ranges <- sort(c(target_ranges, bg_ranges))
    
    # Pass input BED back for metadata
    bed_out <- raw_targets
    
  } else {
    # --- WGS Mode ---
    ranges <- create_wgs_bins(chromlength, wgs_bin_size)
    bed_out <- NULL
  }
  
  # 3. Match BAM Style
  # We processed in Ensembl (1, 2...) style; convert to UCSC if BAM is UCSC
  if (bam_is_ucsc) {
    seqlevelsStyle(ranges) <- "UCSC"
  } else {
    seqlevelsStyle(ranges) <- "Ensembl"
  }
  
  # 4. Count Reads
  counts <- perform_bin_counts(bam_file, ranges, count_source)
  
  # 5. Construct Output
  out <- list(
    input_bam_file = bam_file,
    target_bed_file = target_bed,
    date_count = date(),
    bed = bed_out,
    ranges = ranges,
    chromlength = chromlength,
    genome = detect_genome(bam_file),
    flag = counts$flag,
    count = counts$all,
    count_short = counts$short,
    count_medium = counts$medium,
    count_source = count_source,
    counts_schema_version = COUNTS_SCHEMA_VERSION
  )
  if (is.null(counts$flag)) out$flag <- NULL   # the flag mask belongs to "fragment_midpoint" only
  out
}

# ==============================================================================
# Internal Helper Functions
# ==============================================================================

#' Extract Chromosome Lengths and Style from BAM
#' @return A list containing chromosome lengths and chromosome naming style metadata.
#' @noRd
#' @importFrom Rsamtools BamFile
#' @importFrom GenomicRanges seqinfo seqnames
#' @importFrom GenomeInfoDb seqlengths
#' @importFrom stringr str_detect str_remove
get_bam_info <- function(bam_file) {
  bam_obj <- BamFile(bam_file)
  seq_info <- seqinfo(bam_obj)
  
  # Check style
  is_ucsc <- any(str_detect(seqnames(seq_info), "^chr"))
  
  # Extract lengths for standard chromosomes (1-22, X, Y)
  # We standardize names to Ensembl style (no "chr") for internal processing
  if (is_ucsc) {
    # Extract chr1...chrY
    desired_names <- paste0("chr", c(1:22, "X", "Y"))
    # Chromosomes absent from the BAM are left out
    existing_names <- intersect(desired_names, seqnames(seq_info))
    len_vec <- seqlengths(seq_info)[existing_names]
    names(len_vec) <- str_remove(names(len_vec), "^chr")
  } else {
    desired_names <- c(1:22, "X", "Y")
    existing_names <- intersect(desired_names, seqnames(seq_info))
    len_vec <- seqlengths(seq_info)[existing_names]
  }
  
  # every sequence in the header, for checking that target bins end within their sequence
  header_length <- seqlengths(seq_info)
  names(header_length) <- str_remove(names(header_length), "^chr")

  return(list(chromlength = len_vec, header_length = header_length, is_ucsc = is_ucsc))
}

#' Load and Standardize BED File
#' @return A data.table containing standardized target BED records.
#' @noRd
#' @importFrom data.table fread setnames data.table :=
#' @importFrom stringr str_remove
load_target_bed <- function(target_bed) {
  # track, browser and comment lines are skipped; the first remaining line is a header when its second and third
  # fields are not whole numbers
  lines <- readLines(target_bed)
  lines <- lines[nzchar(trimws(lines)) & !grepl("^(#|track([ \t]|$)|browser([ \t]|$))", lines)]
  if (length(lines) == 0) stop("The BED file holds no intervals: ", target_bed, call. = FALSE)
  first <- strsplit(trimws(lines[1]), "[ \t]+")[[1]]
  has_header <- length(first) < 3 || !all(grepl("^[0-9]+$", first[2:3]))

  bed <- fread(text = lines, header = has_header)
  if (ncol(bed) < 3) stop("BED file must have at least 3 columns")
  if (nrow(bed) == 0) stop("The BED file holds no intervals: ", target_bed, call. = FALSE)
  
  setnames(bed, 1:3, c("chromosome", "start", "end"))
  
  # Add IDs and normalize chromosome names
  bed_name <- if (ncol(bed) >= 4) as.character(bed[[4]]) else rep("", nrow(bed))
  bed_out <- cbind(
    data.table(target = seq_len(nrow(bed)), bed_name = bed_name),
    bed[, .(chromosome, start, end)]
  )
  bed_out[, chromosome := str_remove(as.character(chromosome), "^chr")]
  
  return(bed_out)
}

#' Target Table from a GRanges
#'
#' The table \code{load_target_bed()} makes from a BED file, from the same regions given as a 1-based
#' \code{GRanges}: the start is written back as the BED file states it.
#' @return A data.table containing standardized target records.
#' @noRd
targets_from_granges <- function(gr) {
  bed_name <- if ("name" %in% names(S4Vectors::mcols(gr))) as.character(S4Vectors::mcols(gr)$name) else rep("", length(gr))
  data.table(target = seq_along(gr), bed_name = bed_name,
             chromosome = sub("^chr", "", as.character(GenomicRanges::seqnames(gr))),
             start = GenomicRanges::start(gr) - 1L, end = GenomicRanges::end(gr))
}

#' Create Target Bins
#' @return A GRanges object containing target bins.
#' @noRd
#' @importFrom GenomicRanges makeGRangesFromDataFrame start<- end<- reduce width
create_target_bins <- function(raw_targets) {
  binsize <- 200
  
  # Create GRanges
  gr <- makeGRangesFromDataFrame(raw_targets)
  
  # Extend
  start(gr) <- start(gr) - 50
  end(gr) <- end(gr) + 50
  
  # Ensure minimum width
  widths <- width(gr)
  if (any(widths < 200)) {
    start(gr) <- start(gr) - 50
    end(gr) <- end(gr) + 50
  }
  
  # Merge overlaps
  gr <- reduce(gr)
  
  # Snap to bin size multiples (center aligned)
  w <- width(gr)
  mid <- start(gr) + round(w / 2)
  new_width <- w - w %% binsize
  
  # Split large ranges into smaller bins
  # We construct a data.table to pass to the generic splitter
  dt_ranges <- data.table(
    chromosome = as.character(seqnames(gr)),
    start = mid - new_width / 2,
    end = mid + new_width / 2
  )
  
  final_gr <- split_ranges_into_bins(dt_ranges, binsize)
  return(final_gr)
}

#' Create Background (Antitarget) Bins
#' @return A GRanges object containing background bins.
#' @noRd
#' @importFrom GenomicRanges makeGRangesFromDataFrame reduce gaps start<- end<- width trim
#' @importFrom IRanges trim
#' @importFrom GenomeInfoDb seqlevels<- seqlengths<-
#' @importFrom data.table data.table rbindlist
create_background_bins <- function(raw_targets, chromlength) {
  bg_binsize <- 1e6
  bg_minsize <- 3e5
  
  # 1. Blocked regions: the targets and a 10-base interval at each chromosome end
  dummy_targets <- rbind(
    data.table(target = 0, chromosome = names(chromlength), start = 1, end = 10),
    data.table(target = 0, chromosome = names(chromlength), start = chromlength - 10, end = chromlength)
  )
  
  combined <- rbind(
    raw_targets[, .(target, chromosome = as.character(chromosome), start, end)],
    dummy_targets
  )
  
  # 2. Extend and Reduce blocked regions
  gr_base <- makeGRangesFromDataFrame(combined)
  start(gr_base) <- start(gr_base) - 1000
  end(gr_base) <- end(gr_base) + 1000
  gr_base <- reduce(gr_base)
  
  # 3. Invert to get gaps (The background)
  # Must set seqinfo for gaps() to work on the whole genome
  gr_base <- gr_base[as.character(seqnames(gr_base)) %in% names(chromlength)]
  seqlevels(gr_base) <- names(chromlength)
  suppressWarnings(seqlengths(gr_base) <- chromlength)
  gr_base <- IRanges::trim(gr_base)
  
  gr_bg <- gaps(gr_base)
  gr_bg <- gr_bg[GenomicRanges::strand(gr_bg) == "*"]
  
  # 4. Filter and Resize
  gr_bg <- gr_bg[width(gr_bg) > bg_minsize]
  
  w <- width(gr_bg)
  mid <- start(gr_bg) + round(w / 2)
  
  # Logic: Only shrink if larger than bin size
  new_width <- w
  mask <- w > bg_binsize
  new_width[mask] <- w[mask] - w[mask] %% bg_binsize
  
  # 5. Split
  dt_ranges <- data.table(
    chromosome = as.character(seqnames(gr_bg)),
    start = mid - round(new_width / 2),
    end = mid + round(new_width / 2)
  )
  
  final_gr <- split_ranges_into_bins(dt_ranges, bg_binsize)
  return(final_gr)
}

#' Generic Range Splitter
#' Splits ranges in a data.table into smaller fixed-size bins
#' @return A GRanges object containing split bins.
#' @noRd
#' @param dt_ranges data.table with chromosome, start, end
#' @param bin_size integer size of bins
split_ranges_into_bins <- function(dt_ranges, bin_size) {
  
  # Calculate how many bins fit in each range
  dt_ranges[, n_bins := ceiling((end - start) / bin_size)]
  
  # Expand each range into its bins
  bins_list <- lapply(seq_len(nrow(dt_ranges)), function(i) {
    s <- dt_ranges$start[i]
    e <- dt_ranges$end[i]
    n <- dt_ranges$n_bins[i]
    chrom <- dt_ranges$chromosome[i]
    
    if (n <= 0) return(NULL)
    
    if (n > 1) {
      starts <- seq(s, e - bin_size, by = bin_size) + 1
      ends <- seq(s + bin_size, e, by = bin_size)
      data.table(chromosome = chrom, start = starts, end = ends)
    } else {
      # A range no longer than the bin size is one bin
      data.table(chromosome = chrom, start = s + 1, end = e)
    }
  })
  
  bins_dt <- rbindlist(bins_list)
  if (nrow(bins_dt) > 0) {
    bins_dt[, mid := (start + end) / 2]
    bins_dt[, length := end - start]
    return(makeGRangesFromDataFrame(bins_dt))
  } else {
    return(GRanges())
  }
}

#' Create WGS Bins
#' @return A GRanges object containing WGS bins.
#' @noRd
#' @importFrom data.table data.table rbindlist
#' @importFrom GenomicRanges makeGRangesFromDataFrame
create_wgs_bins <- function(chromlength, bin_size) {
  if (!is.numeric(bin_size) || length(bin_size) != 1 || !is.finite(bin_size) || bin_size < 1 || bin_size != round(bin_size)) {
    stop("wgs_bin_size must be a positive whole number of bases.", call. = FALSE)
  }
  # the last bin ends at least one and less than two bin lengths before the chromosome end
  short <- names(chromlength)[chromlength < 2 * bin_size]
  if (length(short)) {
    stop(sprintf("Chromosome(s) %s are shorter than two bins of %s bases and cannot be tiled.",
                 paste(short, collapse = ", "), format(bin_size, scientific = FALSE)), call. = FALSE)
  }
  bins_list <- lapply(names(chromlength), function(chrom) {
    len <- chromlength[chrom]
    starts <- seq(0, len - bin_size * 2, by = bin_size) + 1
    data.table(
      chromosome = chrom,
      start = starts,
      end = starts + bin_size - 1
    )
  })
  bins <- rbindlist(bins_list)
  makeGRangesFromDataFrame(bins)
}

#' Stop when target bins extend past a chromosome end
#' @param ranges Target bins, chromosome names without the chr prefix.
#' @param chromlength Sequence lengths from the BAM header, named the same way.
#' @return `NULL`, invisibly.
#' @noRd
check_bins_within_chromosomes <- function(ranges, chromlength) {
  chr <- as.character(GenomicRanges::seqnames(ranges))
  len <- as.numeric(chromlength[chr])
  out <- GenomicRanges::start(ranges) < 1 | (!is.na(len) & GenomicRanges::end(ranges) > len)
  if (any(out)) {
    stop(sprintf("%d target bin(s) extend past a chromosome end (first on chromosome %s): a target lies too close to the end.",
                 sum(out), chr[which(out)[1]]), call. = FALSE)
  }
  invisible(NULL)
}

#' Perform BAM Counting
#' @return A list containing total, short-fragment, medium-fragment, and flag-count vectors.
#' @noRd
perform_bin_counts <- function(bam_file, ranges, count_source = DEFAULT_COUNT_SOURCE) {
  # the flag mask belongs to "fragment_midpoint": secondary (256), QC fail (512), supplementary (2048), dropping a
  # record only when all three bits are set
  flag <- if (identical(count_source, LEGACY_COUNT_SOURCE)) 2816 else NULL
  counts <- count_fragment_midpoints(bam_file, ranges, mapq = 20, flag_mask = flag,
                                     count_source = count_source,
                                     tlen_windows = list(all = c(0, 1000), short = c(0, 150), medium = c(0, 300)))
  list(flag = flag, all = counts$all, short = counts$short, medium = counts$medium)
}
