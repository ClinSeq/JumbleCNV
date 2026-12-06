# Two consecutive data points (bin centres, or heterozygous sites in the allelic pass) at least this far apart are
# never in one segment, which would otherwise span genome that was not measured.
SEGMENT_MAX_GAP <- 5e6

#' Run Circular Binary Segmentation (CBS)
#'
#' Prepares the target data by standardizing chromosome names and sorting, smooths single-bin outliers and runs
#' circular binary segmentation per chromosome with the package's own implementation of the published method
#' (`R/cbs.R`, `src/cbs.c`), cutting first wherever two consecutive bin centres are
#' `SEGMENT_MAX_GAP` or more apart. The smoothing step removes single-bin outliers before CBS, improving detection of
#' focal deletions.
#'
#' Breakpoints found from allelic imbalance ([allelic_breakpoints()]) are merged in: one whose interval holds a cut, or
#' would be placed at the bin boundary of one, is that cut, resolved to the bin by the depth channel (in the interval a
#' breakpoint of the log ratios before a cut of the gap rule, and of several the one nearest its middle); a breakpoint
#' of the log ratios becomes `both`, any other cut keeps its source. Any other allelic breakpoint is placed after the
#' last bin whose centre lies at or before the middle of its interval, and that interval is kept on the segment
#' (`bp_lo`, `bp_hi`) rather than rounded to anything. Each segment's `bp_source` says what made its start:
#' `chromosome`, `gap`, `log2`, `allelic` or `both`.
#'
#' @param targets Normalized targets data.table.
#' @param alpha Significance level for segmentation (default: 0.01).
#' @param trim Ignored.
#' @param nperm Number of permutations for the p-value of a split.
#' @param breakpoints Optional allelic breakpoints (`chromosome`, `lo`, `hi`, `forced`) from
#'   [allelic_breakpoints()]; forced ones (the gap rule's) are not evidence and are not merged.
#' @return A list containing the `segments` data.table and the sorted `targets` data.table.
#' @importFrom data.table as.data.table :=
#' @noRd
run_cbs <- function(targets, alpha, trim = 0.05, nperm = 10000, breakpoints = NULL) {
  cbs_segments(cbs_cuts(targets, alpha, nperm), breakpoints)
}

#' The log2 cuts of every chromosome
#'
#' The first half of [run_cbs()]: sorts and standardises the targets, smooths and segments the log ratios of each
#' chromosome, and keeps every cut with the interval it lies in and what made it (`gap` or `log2`), so that the
#' allelic breakpoints can be merged ([cbs_segments()]) without segmenting again.
#'
#' @inheritParams run_cbs
#' @return List: `targets` (sorted, chromosomes numeric), `chrom` (per chromosome: `rows`, the row indices of its
#'   non-missing bins; `y`, their smoothed log2; `mid`, their centres; `cuts`, data.table `cut`, `lo`, `hi`, `source`).
#' @noRd
cbs_cuts <- function(targets, alpha, nperm = 10000) {
  # Copy to avoid mutating caller's data.table by reference
  targets <- data.table::as.data.table(targets)
  targets <- data.table::copy(targets)

  # Standardize and sort
  targets$chromosome <- as.character(targets$chromosome)
  targets[chromosome == "X", chromosome := "23"]
  targets[chromosome == "Y", chromosome := "24"]
  targets$chromosome <- as.numeric(targets$chromosome)
  targets <- targets[order(chromosome, start)]

  per_chrom <- list()
  for (chrom in unique(targets$chromosome)) {
    rows <- which(targets$chromosome == chrom & !is.na(targets$log2))
    if (length(rows) == 0) next
    mid <- (as.numeric(targets$start[rows]) + as.numeric(targets$end[rows])) / 2
    y <- cbs_smooth_pieces(targets$log2[rows], mid, SEGMENT_MAX_GAP)   # each piece between forced gaps on its own
    cuts <- cbs_changepoints(y, alpha = alpha, nperm = nperm, seed = chrom,   # own random stream per chromosome (src/cbs.c)
                             pos = mid, max_gap = SEGMENT_MAX_GAP)
    # every cut with the interval it lies in (between the bins it separates) and what made it
    cut_tab <- data.table::data.table(cut = cuts, lo = as.numeric(targets$end[rows][cuts]),
                                      hi = as.numeric(targets$start[rows][cuts + 1]))
    cut_tab[, source := data.table::fifelse(mid[cut + 1] - mid[cut] >= SEGMENT_MAX_GAP, "gap", "log2")]
    per_chrom[[as.character(chrom)]] <- list(chrom = chrom, rows = rows, y = y, mid = mid, cuts = cut_tab)
  }
  list(targets = targets, chrom = per_chrom)
}

#' Genomic bounds of the log2 segments
#' @param cc The cuts of [cbs_cuts()].
#' @return data.table `chromosome` (character, `X`/`Y` restored), `start_pos`, `end_pos`, one row per log2 segment.
#' @noRd
cbs_segment_bounds <- function(cc) {
  out <- lapply(cc$chrom, function(ch) {
    bounds <- c(0L, ch$cuts$cut, length(ch$rows))
    data.table::data.table(
      chromosome = as.character(ch$chrom),
      start_pos = as.numeric(cc$targets$start[ch$rows[bounds[-length(bounds)] + 1]]),
      end_pos = as.numeric(cc$targets$end[ch$rows[bounds[-1]]]))
  })
  b <- data.table::rbindlist(out)
  b[chromosome == "23", chromosome := "X"]
  b[chromosome == "24", chromosome := "Y"]
  b
}

#' Segments from the cuts, the allelic breakpoints merged in
#'
#' The second half of [run_cbs()]. An allelic breakpoint whose interval (between two heterozygous sites) holds a
#' log2 cut is the same event (`both`); with several, the one nearest the interval's middle, and a cut of the gap
#' rule (which keeps `gap`) only when the interval holds no other. Any other would become a cut after the last bin
#' whose centre lies at or before the interval's middle: if a cut is already there it is the same event (a log2 cut
#' becomes `both`, any other keeps its source), otherwise the new cut carries the interval as `bp_lo`, `bp_hi`. One
#' allelic breakpoint marks or adds at most one cut.
#'
#' @param cc The cuts of [cbs_cuts()].
#' @inheritParams run_cbs
#' @return As [run_cbs()].
#' @noRd
cbs_segments <- function(cc, breakpoints = NULL) {
  targets <- cc$targets
  # Allelic breakpoints by numeric chromosome, the gap rule's own cuts left out
  abp <- NULL
  if (!is.null(breakpoints) && nrow(breakpoints) > 0) {
    abp <- data.table::as.data.table(breakpoints)[forced == FALSE]
    abp[, chrom := as.numeric(data.table::fcase(chromosome == "X", "23", chromosome == "Y", "24",
                                                 default = as.character(chromosome)))]
  }

  # segment bounds are row indices (maploc = seq_len(nrow(targets)) as before) of the first and last non-missing bin
  maploc <- seq_len(nrow(targets))
  seg_list <- list()
  for (ch in cc$chrom) {
    chrom <- ch$chrom; rows <- ch$rows; y <- ch$y; mid <- ch$mid
    cut_tab <- data.table::copy(ch$cuts)
    if (!is.null(abp)) {
      for (a in which(abp$chrom == chrom)) {
        lo_a <- abp$lo[a]; hi_a <- abp$hi[a]; mid_a <- (lo_a + hi_a) / 2
        k <- sum(mid <= mid_a)                               # the new cut would fall after row k
        cut_mid <- (cut_tab$lo + cut_tab$hi) / 2
        # one cut at most: of those in the interval the nearest its middle, a log2 cut before a gap cut; with none
        # in it, the cut already after row k
        inside <- which(cut_mid >= lo_a & cut_mid <= hi_a)
        not_gap <- inside[cut_tab$source[inside] != "gap"]
        same <- if (length(not_gap) > 0) not_gap else inside
        if (length(same) == 0) same <- which(cut_tab$cut == k)
        if (length(same) > 0) {                              # the depth channel already has this breakpoint
          same <- same[which.min(abs(cut_mid[same] - mid_a))]
          cut_tab[same, source := data.table::fifelse(source == "log2", "both", source)]
          next
        }
        if (k < 1 || k >= length(rows)) next
        cut_tab <- rbind(cut_tab, data.table::data.table(cut = k, lo = lo_a, hi = hi_a, source = "allelic"))
      }
      data.table::setorder(cut_tab, cut)
    }
    bounds <- c(0L, cut_tab$cut, length(rows))
    for (q in seq_len(length(bounds) - 1)) {
      idx <- (bounds[q] + 1):bounds[q + 1]
      seg_list[[length(seg_list) + 1]] <- data.table::data.table(
        chromosome = chrom, start = maploc[rows[idx[1]]], end = maploc[rows[idx[length(idx)]]],
        nbrOfLoci = length(idx), mean = round(mean(y[idx]), 4),
        bp_source = if (q == 1) "chromosome" else cut_tab$source[q - 1],
        bp_lo = if (q == 1) NA_real_ else cut_tab$lo[q - 1],
        bp_hi = if (q == 1) NA_real_ else cut_tab$hi[q - 1])
    }
  }
  segments <- data.table::rbindlist(seg_list)

  # Convert numeric representations back to character X/Y
  segments[, chromosome := as.character(chromosome)]
  segments[chromosome == "23", chromosome := "X"]
  segments[chromosome == "24", chromosome := "Y"]

  targets[, chromosome := as.character(chromosome)]
  targets[chromosome == "23", chromosome := "X"]
  targets[chromosome == "24", chromosome := "Y"]

  return(list(segments = segments, targets = targets))
}

#' Process and Map Segments to Targets
#'
#' Filters out invalid segments, assigns segment IDs to the target bins, 
#' and recalculates the median log-ratio for each segment.
#'
#' @param segments Segmentation data.table from CBS.
#' @param targets Sorted targets data.table.
#' @return A list containing the updated `segments` and `targets` data.tables.
#' @importFrom data.table :=
#' @importFrom stats median
#' @noRd
process_segments <- function(segments, targets) {
  # Filter out NAs
  segments <- segments[!is.na(chromosome) & !is.na(mean)]
  
  # Add genomic positions based on target bins
  segments[, start_pos := targets$start[ceiling(start)]]
  segments[, end_pos := targets$end[floor(end)]]
  
  # Initialize new columns
  targets[, segment := as.integer(NA)]
  segments[, genes := ""]
  segments[, relevance := ""]
  
  for (i in seq_len(nrow(segments))) {
    idx_start <- ceiling(segments$start[i])
    idx_end <- floor(segments$end[i])
    
    # Map segment ID back to target bins
    targets[idx_start:idx_end, segment := i]
    
    # The segment value is the median of its bins' log2
    seg_mean <- median(targets[idx_start:idx_end]$log2, na.rm = TRUE)
    segments$mean[i] <- seg_mean
    
    # Store actual bin names/indices instead of row indices
    segments$start[i] <- targets$bin[idx_start]
    segments$end[i] <- targets$bin[idx_end]
  }
  
  return(list(segments = segments, targets = targets))
}

#' Annotate Segments with Bands, Genes and a Gene List
#'
#' Adds the cytoband span (`band`), the genes a segment overlaps (`genes`, from the reference's gene annotation) and,
#' when a gene list is given, the listed genes whose exons the segment overlaps (`relevance`, `SYMBOL` or
#' `SYMBOL|label`). Each part is filled from what is available; the rest stays empty.
#'
#' @param segments Processed segments data.table.
#' @param gene_table A gene list placed on the annotation (`resolve_gene_list()`), or `NULL`.
#' @param exons Data.table of exons with coordinates (the reference's `allexons`), or `NULL`.
#' @param allgenes Data.table of all protein-coding genes, or `NULL`.
#' @param cytobands Data.table of cytoband coordinates, or `NULL`.
#' @return The annotated `segments` data.table.
#' @importFrom GenomicRanges makeGRangesFromDataFrame findOverlaps
#' @importFrom data.table as.data.table :=
#' @noRd
annotate_segments <- function(segments, gene_table = NULL, exons = NULL, allgenes = NULL, cytobands = NULL) {
  if (nrow(segments) == 0) return(segments)
  has <- function(x) !is.null(x) && is.data.frame(x) && nrow(x) > 0
  if (!"genes" %in% names(segments)) segments[, genes := ""]
  if (!"relevance" %in% names(segments)) segments[, relevance := ""]
  segments[, band := ""]

  segments[, start_pos := as.numeric(start_pos)]
  segments[, end_pos := as.numeric(end_pos)]
  segranges <- makeGRangesFromDataFrame(
    segments[, .(chromosome, start = start_pos, end = end_pos)],
    seqnames.field = "chromosome", start.field = "start", end.field = "end", keep.extra.columns = FALSE
  )

  if (has(cytobands)) {
    cyto_gr <- makeGRangesFromDataFrame(cytobands, seqnames.field = "chromosome", start.field = "start", end.field = "end", keep.extra.columns = TRUE)
    cyto_overlap <- as.data.table(findOverlaps(segranges, cyto_gr))
    for (i in seq_len(nrow(segments))) {
      c_ix <- cyto_overlap[queryHits == i]$subjectHits
      if (length(c_ix) > 0) {
        bands <- cytobands$band[c_ix]
        if (length(bands) == 1) {
          segments[i, band := paste0(segments$chromosome[i], bands)]
        } else {
          # e.g., 17q21.2-q21.31
          segments[i, band := paste0(segments$chromosome[i], bands[1], "-", bands[length(bands)])]
        }
      }
    }
  }

  gene_overlap <- NULL
  if (has(gene_table)) {
    generanges <- makeGRangesFromDataFrame(gene_table, seqnames.field = "chromosome", start.field = "start", end.field = "end",
                                           keep.extra.columns = TRUE)
    gene_overlap <- as.data.table(findOverlaps(segranges, generanges))
  }
  exon_overlap <- NULL
  if (has(gene_table) && has(exons)) {
    exons_prep <- exons[, .(chromosome = `Chromosome/scaffold name`, start = `Exon region start (bp)`,
                            end = `Exon region end (bp)`, id = `Gene stable ID`)]
    exonranges <- makeGRangesFromDataFrame(exons_prep, seqnames.field = "chromosome", start.field = "start", end.field = "end",
                                           keep.extra.columns = TRUE)
    exon_overlap <- as.data.table(findOverlaps(segranges, exonranges))
  }
  allgene_overlap <- NULL
  if (has(allgenes)) {
    allgene_gr <- makeGRangesFromDataFrame(allgenes, seqnames.field = "Chromosome/scaffold name", start.field = "Gene start (bp)", end.field = "Gene end (bp)", keep.extra.columns = TRUE)
    allgene_overlap <- as.data.table(findOverlaps(segranges, allgene_gr))
  }

  for (i in seq_len(nrow(segments))) {
    n_genes <- 0
    if (!is.null(allgene_overlap)) {
      a_ix <- allgene_overlap[queryHits == i]$subjectHits
      n_genes <- length(a_ix)
      if (n_genes > 10) {
        segments[i, genes := paste0(n_genes, " genes")]
      } else if (n_genes > 0) {
        segments[i, genes := paste(allgenes$`Gene name`[a_ix], collapse = ",")]
      }
    } else if (!is.null(gene_overlap)) {
      c_ix <- gene_overlap[queryHits == i]$subjectHits
      n_genes <- length(c_ix)
      if (n_genes > 10) {
        segments[i, genes := paste0(n_genes, " genes")]
      } else if (n_genes > 0) {
        segments[i, genes := paste(gene_table$symbol[c_ix], collapse = ",")]
      }
    }

    if (!is.null(exon_overlap)) {
      gene_ix <- gene_overlap[queryHits == i]$subjectHits
      if (length(gene_ix) > 0) {
        listed <- gene_table[gene_ix]
        exon_ids <- exons_prep$id[exon_overlap[queryHits == i]$subjectHits]
        listed <- listed[gene_id %in% exon_ids]
        if (nrow(listed) > 0) {
          lab <- ifelse(is.na(listed$label), listed$symbol, paste0(listed$symbol, "|", listed$label))
          segments[i, relevance := paste(unique(lab), collapse = ",")]
        }
      }
    }
  }

  return(segments)
}

#' Segment Data
#'
#' Main wrapper function that performs segmentation on normalized log-ratios
#' with outlier smoothing and circular binary segmentation (`run_cbs`), merges the breakpoints the allelic pass
#' finds from heterozygous sites ([allelic_breakpoints()]), assigns mapped segments
#' to targets, adds the allelic summaries per segment and optionally annotates the data.
#'
#' @param targets Normalized targets data.table.
#' @param alpha Significance level for segmentation (default: 0.01, or 1e-5 for WGS).
#' @param gene_table Optional gene list placed on the annotation (`resolve_gene_list()`).
#' @param exons Optional data.table of exons (the reference's `allexons`).
#' @param allgenes Optional data.table of all genes for annotation.
#' @param cytobands Optional data.table of cytobands.
#' @param snp_table Classified SNP table (`site_class`), or `NULL` for the log2 pass alone.
#' @param sex `"male"`, `"female"` or `NA`: whether X enters the allelic pass.
#' @return A list containing the segment table, the updated targets with segment IDs, and `allelic` (`phi`, `n_het`,
#'   `n_breakpoints`, the segments whose start is `allelic` or `both`; `NULL` without SNPs).
#' @noRd
segment_data <- function(targets, alpha = NULL, gene_table = NULL, exons = NULL, allgenes = NULL, cytobands = NULL,
                         snp_table = NULL, sex = NA_character_) {
  if (is.null(alpha)) alpha <- 0.01

  # 1. The log2 cuts of every chromosome
  cc <- cbs_cuts(targets, alpha)

  # 1b. Breakpoints from allelic imbalance, with the same alpha; the overdispersion is estimated within the log2
  # segments, so an aneuploid genome does not inflate it
  ab <- allelic_breakpoints(snp_table, sex = sex, alpha = alpha, segments = cbs_segment_bounds(cc))

  # 1c. Segments, the allelic breakpoints merged in
  cbs_results <- cbs_segments(cc, if (is.null(ab)) NULL else ab$breakpoints)
  
  # 2. Map and Process Segments
  processed <- process_segments(cbs_results$segments, cbs_results$targets)
  segments <- processed$segments
  targets <- processed$targets
  segments <- add_allelic_summaries(segments, if (is.null(ab)) NULL else ab$het)
  
  # 3. Bands, genes and the listed genes, from what is available
  segments <- annotate_segments(segments, gene_table, exons, allgenes, cytobands)

  allelic <- if (is.null(ab)) NULL else list(phi = ab$phi, n_het = ab$n_het,
                                               n_breakpoints = sum(segments$bp_source %in% c("allelic", "both")))
  return(list(segments = segments, targets = targets, allelic = allelic))
}
