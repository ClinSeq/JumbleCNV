#' Load Reference Data
#'
#' @param reference_file Path to reference RDS file or reference object
#' @param annotation_mode Annotation handling mode.
#' @return Reference object
#' @noRd
load_reference_data <- function(reference_file, annotation_mode = "auto") {
  if (is.character(reference_file)) {
    message("Loading reference: ", reference_file)
    reference <- readRDS(reference_file)
  } else {
    reference <- reference_file
  }
  normalize_reference_object(reference, annotation_mode = annotation_mode)
}

#' Load or Generate Counts
#'
#' @param bam_file Path to BAM file or counts RDS
#' @param reference Reference object
#' @param output_dir Output directory
#' @return Counts list
#' @noRd
load_or_generate_counts <- function(bam_file, reference, output_dir) {
  # Check if input is pre-computed counts
  if (grepl("\\.(RDS|tsv|tsv\\.gz)$", bam_file, ignore.case = TRUE)) {
    # pre-computed counts of any released shape: read_counts() repairs legacy artefacts, matches chromosome names,
    # reorders to the reference and refuses a different kind of count
    counts <- read_counts(bam_file, reference)
  } else {
    counts <- generate_counts_from_bam(bam_file, reference, output_dir)
  }
  return(counts)
}

#' Reorder Counts to Match Reference
#'
#' @param counts Counts object
#' @param reference Reference object
#' @return Reordered counts
#' @noRd
reorder_counts_to_reference <- function(counts, reference) {
  if (!is.null(counts$ranges) && !is.null(reference$ranges)) {
    if (!identical(counts$ranges, reference$ranges)) {
      message("Reordering input counts to match reference template...")
      
      ol <- GenomicRanges::findOverlaps(reference$ranges, counts$ranges, type = "equal")
      
      if (length(ol) != length(reference$ranges)) {
        warning("Input counts RDS does not fully match reference ranges. Some bins may be missing or mismatched.")
      }
      
      map <- rep(NA, length(reference$ranges))
      map[S4Vectors::queryHits(ol)] <- S4Vectors::subjectHits(ol)
      
      if (any(is.na(map))) {
        stop("Fatal: Input counts RDS ranges do not cover all reference ranges.")
      }
      
      # Reorder counts
      counts <- subset_count_vectors(counts, map, ranges = TRUE)
    }
  }
  return(counts)
}

#' Generate Counts from BAM File
#'
#' @param bam_file Path to BAM file
#' @param reference Reference object
#' @param output_dir Output directory
#' @return Counts list
#' @noRd
generate_counts_from_bam <- function(bam_file, reference, output_dir) {
  # a BAM file is counted as the reference's kind of count
  source <- reference_count_source(reference)
  if (!source %in% COUNT_SOURCES) {
    stop("The reference holds counts of kind '", source, "'; a BAM file is counted as '",
         paste(COUNT_SOURCES, collapse = "' or '"), "', and kinds are never mixed.", call. = FALSE)
  }
  # the flag mask belongs to "fragment_midpoint"
  flag <- if (!identical(source, LEGACY_COUNT_SOURCE)) NULL else if (!is.null(reference$flag)) reference$flag else 2816

  # The reference's bins in the BAM's chromosome naming, as generate_counts() names the bins it counts.
  bins <- reference$ranges
  if (get_bam_info(bam_file)$is_ucsc) seqlevelsStyle(bins) <- "UCSC" else seqlevelsStyle(bins) <- "Ensembl"
  bam_lengths <- Rsamtools::scanBamHeader(bam_file)[[1]]$targets
  in_bam <- names(bam_lengths)
  absent <- setdiff(GenomeInfoDb::seqlevelsInUse(bins), in_bam)
  if (length(absent) > 0) {
    stop("The reference has bins on chromosomes the BAM file does not have: ", paste(absent, collapse = ", "),
         ". The BAM file and the reference must be on the same genome.", call. = FALSE)
  }
  if (!is.null(reference$chromlength) && !is.null(names(reference$chromlength))) {
    ref_len <- stats::setNames(as.numeric(reference$chromlength), sub("^chr", "", names(reference$chromlength)))
    bam_len <- stats::setNames(as.numeric(bam_lengths), sub("^chr", "", in_bam))
    used <- intersect(sub("^chr", "", GenomeInfoDb::seqlevelsInUse(bins)), intersect(names(ref_len), names(bam_len)))
    differ <- used[ref_len[used] != bam_len[used]]
    if (length(differ) > 0) {
      stop("Chromosome lengths in the BAM file differ from the reference's (", paste(utils::head(differ, 3), collapse = ", "),
           "). The BAM file and the reference must be on the same genome.", call. = FALSE)
    }
  }

  message("Counting reads as '", source, "', the reference's kind of count...")
  n <- count_fragment_midpoints(bam_file, bins, mapq = 20, flag_mask = flag, count_source = source,
                                tlen_windows = list(count = c(0, 1000), count_short = c(0, 150), count_medium = c(0, 300)))
  counts <- list(
    input_bam_file = bam_file,
    ranges = reference$ranges,
    chromlength = reference$chromlength,
    count = n$count,
    count_short = n$count_short,
    count_medium = n$count_medium,
    flag = flag,
    genome = reference$genome,
    count_source = source,
    counts_schema_version = COUNTS_SCHEMA_VERSION
  )
  if (is.null(flag)) counts$flag <- NULL
  # a targeted reference's BED name and rows, so that the saved counts can build a reference of the same design
  if (!is_wgs_reference(reference) && !is.null(reference$target_bed_file)) {
    counts$target_bed_file <- reference$target_bed_file
    if (length(reference$allcounts) > 0 && !is.null(reference$allcounts[[1]]$bed)) counts$bed <- reference$allcounts[[1]]$bed
  }

  saveRDS(counts, file.path(output_dir, paste0(basename(bam_file), ".counts.RDS")))
  counts
}

#' Prepare Targets Data Table
#'
#' @param reference Reference object
#' @param counts Counts object
#' @param bam_file BAM file path
#' @param exclude_long_fragments If TRUE, use count_medium (<=300bp) instead of
#'   count (fragments up to 1,000 bp) as the main depth signal.
#' @return Targets data.table
#' @noRd
prepare_targets <- function(reference, counts, bam_file, exclude_long_fragments = FALSE) {
  targets <- data.table::copy(reference$target_template)
  targets[, chromosome := clean_chrom_names(chromosome)]
  
  sample_name <- basename(bam_file)
  targets[, sample := sample_name]
  
  if (exclude_long_fragments && !is.null(counts$count_medium)) {
    targets[, count := counts$count_medium]
  } else {
    targets[, count := counts$count]
  }
  targets[, count_short := counts$count_short]
  
  if (!is.null(counts$count_all)) {
    targets[, count_all := counts$count_all]
  }
  
  targets <- annotate_tiled_bins(targets)
  
  return(targets)
}

#' Annotate Tiled Bins
#'
#' @param targets Targets data.table
#' @return Targets with tiled annotations
#' @noRd
annotate_tiled_bins <- function(targets) {
  targets[, left := c(Inf, abs(diff(mid)))]
  targets[, right := c(abs(diff(mid)), Inf)]
  targets[, farthest := left]
  targets[right > left, farthest := right]
  targets[, is_tiled := FALSE]
  targets[farthest < 250, is_tiled := TRUE]
  targets[, c("left", "right", "farthest") := NULL]
  
  if (sum(targets$is_tiled == TRUE) > 500) {
    targets[is_tiled == TRUE, type := "tiled"]
  }
  
  return(targets)
}

#' Add Gene Annotations to Targets
#'
#' @param targets Targets data.table
#' @param reference Reference object
#' @return Targets with gene annotations
#' @noRd
add_gene_annotations <- function(targets, reference) {
  if (!"gene" %in% names(targets)) {
    targets[, gene := ""]
  }

  allgenes <- reference_annotation_table(reference, "allgenes")
  if (!is.null(allgenes)) {
    
    binranges <- GenomicRanges::makeGRangesFromDataFrame(targets,
                                                         seqnames.field = "chromosome",
                                                         start.field = "start", end.field = "end"
    )
    
    generanges <- GenomicRanges::makeGRangesFromDataFrame(allgenes,
                                                          seqnames.field = "Chromosome/scaffold name",
                                                          start.field = "Gene start (bp)", end.field = "Gene end (bp)",
                                                          keep.extra.columns = TRUE
    )
    
    ov <- GenomicRanges::findOverlaps(binranges, generanges)
    
    mapping <- data.table::data.table(
      bin_id = S4Vectors::queryHits(ov),
      gene_symbol = allgenes$`Gene name`[S4Vectors::subjectHits(ov)]
    )
    
    mapping_agg <- mapping[, .(gene = paste(unique(gene_symbol), collapse = ",")), by = bin_id]
    targets[mapping_agg$bin_id, gene := mapping_agg$gene]
  }
  
  return(targets)
}

#' Add Cytoband Annotations to Targets
#'
#' @param targets Targets data.table
#' @param reference Reference object
#' @return Targets with cytoband annotations
#' @noRd
add_cytoband_annotations <- function(targets, reference) {
  targets[, band := ""]
  cytobands <- reference_annotation_table(reference, "cytobands")
  if (!is.null(cytobands)) {
    binranges <- GenomicRanges::makeGRangesFromDataFrame(targets,
                                                         seqnames.field = "chromosome",
                                                         start.field = "start", end.field = "end"
    )
    cyto_gr <- GenomicRanges::makeGRangesFromDataFrame(cytobands,
                                                       seqnames.field = "chromosome",
                                                       start.field = "start", end.field = "end",
                                                       keep.extra.columns = TRUE
    )
    
    ov <- GenomicRanges::findOverlaps(binranges, cyto_gr)
    
    mapping <- data.table::data.table(
      bin_id = S4Vectors::queryHits(ov),
      band = cytobands$band[S4Vectors::subjectHits(ov)]
    )
    mapping <- mapping[!is.na(band) & band != ""]
    
    if (nrow(mapping) > 0) {
      agg <- mapping[, .(band_coll = {
        bands <- unique(band)
        if (length(bands) == 1) bands else paste0(bands[1], "-", bands[length(bands)])
      }), by = bin_id]
      targets[agg$bin_id, band := paste0(targets$chromosome[agg$bin_id], agg$band_coll)]
    }
  }
  return(targets)
}

#' Add Exon Annotations to Targets
#'
#' @param targets Targets data.table
#' @param reference Reference object
#' @return Targets with exon annotations
#' @noRd
add_exon_annotations <- function(targets, reference) {
  allexons <- reference_annotation_table(reference, "allexons")
  if (!is.null(allexons)) {
    
    exons_dt <- unique(allexons[, .(
      id = `Gene stable ID`,
      chromosome = `Chromosome/scaffold name`,
      start = `Exon region start (bp)`,
      end = `Exon region end (bp)`
    )])
    
    if (nrow(exons_dt) > 0) {
      binranges <- GenomicRanges::makeGRangesFromDataFrame(targets,
                                                           seqnames.field = "chromosome",
                                                           start.field = "start",
                                                           end.field = "end"
      )
      exonranges <- GenomicRanges::makeGRangesFromDataFrame(exons_dt,
                                                            seqnames.field = "chromosome",
                                                            start.field = "start",
                                                            end.field = "end"
      )
      
      exon_overlap <- data.table::as.data.table(
        GenomicRanges::findOverlaps(binranges, exonranges)
      )
      targets[unique(exon_overlap$queryHits), type := "exonic"]
    }
  }
  
  targets[is_target == FALSE, type := "background"]
  
  return(targets)
}

#' Whether a reference is whole-genome
#'
#' The builder records `target_bed_file = "wgs"` for whole-genome counts; every step reads the design from it.
#' @param reference Reference object.
#' @return Logical scalar.
#' @noRd
is_wgs_reference <- function(reference) {
  identical(reference$target_bed_file, "wgs")
}

#' Running median over the values present
#'
#' `stats::runmed()` over the non-missing values, with the window narrowed to the largest odd number not above their
#' count; missing values stay missing.
#' @noRd
runmed_present <- function(x, k) {
  out <- rep(NA_real_, length(x))
  ok <- which(!is.na(x))
  if (!length(ok)) return(out)
  k <- min(k, length(ok))
  if (k %% 2 == 0) k <- k - 1
  out[ok] <- stats::runmed(x[ok], k)
  out
}

#' Apply X Chromosome Correction
#'
#' @param targets Targets data.table
#' @param is_wgs Logical indicating if WGS data
#' @return Corrected targets
#' @noRd
apply_x_chromosome_correction <- function(targets, is_wgs) {
  if (is_wgs) return(targets)
  temp <- targets[chromosome == "X" & !is.na(log2)]
  if (nrow(temp) == 0) return(targets)
  temp[, pos_1M := 1 * round(start / 1e6)]
  temp[, bg := as.numeric(NA)][, bg := median(log2[is_target == FALSE], na.rm = TRUE), by = pos_1M]
  temp[, tg := as.numeric(NA)][, tg := median(log2[is_target == TRUE & is_tiled == FALSE], na.rm = TRUE), by = pos_1M]
  temp <- unique(temp[, .(pos_1M, bg, tg)])
  temp[, dif := runmed_present(bg, 11) - runmed_present(tg, 11)]
  x_correct <- suppressWarnings(stats::median(temp$dif, na.rm = TRUE))
  if (!is.finite(x_correct)) {
    message("X chromosome panel correction not applied: no 1 Mb window on X has both background and untiled target bins.")
    return(targets)
  }
  # added to every X target bin, then held within the clamp of docs/METHODS.md 4.7
  targets[chromosome == "X" & is_target == TRUE, log2 := pmin(pmax(log2 + x_correct, -5), 7)]
  targets
}

#' Perform Segmentation
#'
#' @param targets Targets data.table
#' @param reference Reference object
#' @param alltargets Original targets before filtering
#' @param snp_table Classified SNP table, or `NULL`
#' @param sex Sex inferred from the heterozygous sites (`infer_sex_from_het()`), or `NA`
#' @param gene_table A gene list placed on the annotation (`resolve_gene_list()`), or `NULL`
#' @return List with targets, segments and `allelic`
#' @noRd
perform_segmentation <- function(targets, reference, alltargets, snp_table = NULL, sex = NA_character_, gene_table = NULL) {
  message("Segmenting...")
  
  alpha <- 0.01
  if (is_wgs_reference(reference)) alpha <- 1e-5
  
  exons <- reference_annotation_table(reference, "allexons")
  allgenes <- reference_annotation_table(reference, "allgenes")
  cytobands <- reference_annotation_table(reference, "cytobands")
  
  seg_res <- segment_data(targets,
                          alpha = alpha,
                          gene_table = gene_table,
                          exons = exons,
                          allgenes = allgenes,
                          cytobands = cytobands,
                          snp_table = snp_table,
                          sex = sex
  )
  targets <- seg_res$targets
  segments <- seg_res$segments
  
  # Add back the bins removed during filtering. The normalized and segmented table is authoritative for the bins
  # that survived processing; their rows are not replaced.
  missing_bins <- alltargets[!bin %in% targets$bin]
  if (nrow(missing_bins) > 0) {
    targets <- data.table::rbindlist(list(targets, missing_bins), fill = TRUE)
  }
  targets <- targets[order(bin)]
  
  targets[, smooth_log2 := stats::runmed(log2, k = 7), by = chromosome]
  
  return(list(targets = targets, segments = segments, allelic = seg_res$allelic))
}

#' Compute Copy-Number Features and Add MAF to Targets
#'
#' Maps allele frequency data back to target bins, including local SNP background estimation for somatic
#' variant filtering.
#'
#' @details
#' This function performs two tasks:
#'
#' \strong{1. MAF mapping:} Maps the major allele fraction (column \code{maf}) from germline
#' SNPs to target bins via genomic overlap. Also maps the 5 Mb-scale
#' \code{long_median} from the 5 Mb binning (\code{\link{cn_feature_bins}}) back to target bins using
#' nearest-neighbor matching.
#'
#' \strong{2. Local SNP background estimation:} Computes a per-bin
#' \code{local_snp_bg} value representing the expected germline MAF in the
#' neighborhood of each bin (`local_snp_bg` in the bins output; see \code{docs/METHODS.md} Section 7.2).
#'
#' The local SNP background is computed in two steps:
#' \itemize{
#'   \item \emph{Within-segment smoothing:} MAF values are smoothed with a
#'     running median (k=9) within each CBS segment, then linearly
#'     interpolated to fill gaps.
#'   \item \emph{Cross-segment extrapolation:} Segments without any germline
#'     SNP data inherit the background MAF of the adjacent segment with data whose log2
#'     ratio is closer, as the more likely to share its allelic state. If no adjacent segments have data, a default of 0.5 (no
#'     imbalance) is used.
#' }
#'
#' @param targets Targets data.table
#' @param snp_table SNP data.table
#' @param reference Reference object
#' @return The updated targets data.table.
#' @noRd
compute_maf_and_background <- function(targets, snp_table, reference) {
  if (is.null(snp_table)) {
    targets[, maf := as.numeric(NA)]
    targets[, long_median := as.numeric(NA)]
    targets[, local_snp_bg := as.numeric(NA)]
    return(targets)
  }

  message("Mapping allele ratios to bins...")
  genome_version <- if (!is.null(reference$genome)) reference$genome else "hg19"
  bins_final <- cn_feature_bins(targets, snp_table, genome = genome_version)
  targets[, long_median := as.numeric(NA)]
  targets[, local_snp_bg := as.numeric(NA)]
  if (!is.null(bins_final) && nrow(bins_final) > 0) {
    br <- GenomicRanges::makeGRangesFromDataFrame(bins_final, seqnames.field = "chromosome", start.field = "start", end.field = "end")
    tr <- GenomicRanges::makeGRangesFromDataFrame(targets, seqnames.field = "chromosome", start.field = "start", end.field = "end")
    near_idx <- GenomicRanges::nearest(tr, br, select = "arbitrary", ignore.strand = TRUE)
    
    valid <- !is.na(near_idx)
    if (any(valid)) {
      targets[valid, long_median := bins_final$long_median[near_idx[valid]]]
      targets[valid, local_snp_bg := bins_final$maf[near_idx[valid]]]
    }
  }
  
  # Map MAF to targets
  snps_sub <- snp_table[allele_ratio > .02 & allele_ratio < .98]
  snps_sub[, maf := 0.5 + abs(allele_ratio - 0.5)]
  
  targetranges <- GenomicRanges::makeGRangesFromDataFrame(targets,
                                                          seqnames.field = "chromosome",
                                                          start.field = "start",
                                                          end.field = "end",
                                                          ignore.strand = TRUE
  )
  snpranges <- GenomicRanges::makeGRangesFromDataFrame(snps_sub,
                                                       seqnames.field = "chromosome",
                                                       start.field = "start",
                                                       end.field = "end",
                                                       ignore.strand = TRUE
  )
  
  hits <- GenomicRanges::findOverlaps(snpranges, targetranges)
  
  targets[, maf := as.numeric(NA)]
  targets[S4Vectors::subjectHits(hits), maf := snps_sub[S4Vectors::queryHits(hits)]$maf]
  
  # Local germline background
  # 1. Smooth within segment
  targets[, local_snp_bg := as.numeric(NA)]
  
  safe_runmed <- function(x) {
    valid <- !is.na(x)
    n <- sum(valid)
    if (n == 0) return(x)
    if (n <= 2) {
      x[valid] <- median(x[valid])
      return(x)
    }
    k <- min(9, n)
    if (k %% 2 == 0) k <- k - 1
    x[valid] <- stats::runmed(x[valid], k)
    return(x)
  }
  
  targets[, local_snp_bg := safe_runmed(maf), by = segment]
  
  targets[, local_snp_bg := {
    if (sum(!is.na(local_snp_bg)) >= 2) {
      stats::approx(seq_len(.N), local_snp_bg, xout = seq_len(.N), rule = 2)$y
    } else if (sum(!is.na(local_snp_bg)) == 1) {
      rep(mean(local_snp_bg, na.rm = TRUE), .N)
    } else {
      rep(as.numeric(NA), .N)
    }
  }, by = segment]
  
  # 2. Extrapolate missing segments strictly from structurally adjacent valid logR boundaries
  for (chr in unique(targets$chromosome)) {
    chr_idx <- which(targets$chromosome == chr)
    seg_ids <- unique(targets$segment[chr_idx])
    if (length(seg_ids) == 0) next
    
    seg_summary <- lapply(seg_ids, function(s) {
      idx <- which(targets$segment == s & targets$chromosome == chr)
      list(segment = s, log2 = median(targets$smooth_log2[idx], na.rm = TRUE), bg = median(targets$local_snp_bg[idx], na.rm = TRUE))
    })
    seg_dt <- data.table::rbindlist(seg_summary)
    
    valid_indices <- which(!is.na(seg_dt$bg))
    if (length(valid_indices) == 0) {
      targets[chromosome == chr, local_snp_bg := 0.5]
    } else {
      for (i in which(is.na(seg_dt$bg))) {
        left_idx <- valid_indices[valid_indices < i]
        left_idx <- if (length(left_idx) > 0) max(left_idx) else NA
        
        right_idx <- valid_indices[valid_indices > i]
        right_idx <- if (length(right_idx) > 0) min(right_idx) else NA
        
        if (is.na(left_idx)) {
          best_bg <- seg_dt$bg[right_idx]
        } else if (is.na(right_idx)) {
          best_bg <- seg_dt$bg[left_idx]
        } else {
          dist_left <- abs(seg_dt$log2[i] - seg_dt$log2[left_idx])
          dist_right <- abs(seg_dt$log2[i] - seg_dt$log2[right_idx])
          if (is.na(dist_left) && is.na(dist_right)) {
            best_bg <- seg_dt$bg[left_idx]
          } else if (is.na(dist_left)) {
            best_bg <- seg_dt$bg[right_idx]
          } else if (is.na(dist_right)) {
            best_bg <- seg_dt$bg[left_idx]
          } else {
            best_bg <- if (dist_left <= dist_right) seg_dt$bg[left_idx] else seg_dt$bg[right_idx]
          }
        }
        targets[chromosome == chr & segment == seg_dt$segment[i], local_snp_bg := best_bg]
      }
    }
  }
  
  return(targets)
}

#' Generate and Save Plots
#'
#' @param targets Targets data.table
#' @param segments Segments data.table
#' @param reference Reference object
#' @param output_dir Output directory
#' @param sample_name Sample name
#' @param snp_table SNP table
#' @param hrd_table JumbleHRD score table
#' @param variability The sample's `cn_variability` row (the arms measured, stated on the sweep plot)
#' @param somatic Somatic variants table
#' @return Invisibly returns the generated plot object or NULL after writing plot output.
#' @noRd
generate_plots <- function(targets, segments, reference, output_dir, 
                           sample_name, snp_table, somatic, qc_metrics = NULL,
                           hrd_table = NULL, variability = NULL, gene_table = NULL) {
  message("Plotting...")
  
  annotate_targets(targets, gene_table)
  
  plot_title <- sample_name
  if (!is.null(qc_metrics)) {
    plot_title <- sprintf("%s | GC bias (residual): %.3f | Noise: %.3f (expected %.3f) | Waviness: %.3f",
                          sample_name,
                          qc_metrics$gc_bias_residual[[1]],
                          qc_metrics$noise[[1]],
                          qc_metrics$noise_expected[[1]],
                          qc_metrics$waviness[[1]])
  }
  
  plot_file <- file.path(output_dir, paste0(sample_name, ".png"))
  plot_results(targets, segments,
               reference = reference,
               output_file = plot_file, title = plot_title,
               snp_table = snp_table,
               hrd_table = hrd_table,
               somatic_table = somatic,
               gene_table = gene_table
  )
  
  if (!is.null(hrd_table)) {
    hrd_plot_file <- file.path(output_dir, paste0(sample_name, ".jumble_hrd.png"))
    tryCatch(
      {
        plot_hrd_sweep(hrd_table, targets, hrd_plot_file, title = sample_name, variability = variability)
      },
      error = function(e) {
        warning("Failed to create the JumbleHRD plot: ", conditionMessage(e))
      }
    )
  }

}

#' Save Analysis Results
#'
#' @param targets Targets data.table
#' @param segments Segments data.table
#' @param snp_table SNP table
#' @param qc_metrics QC metrics table
#' @param output_dir Output directory
#' @param sample_name Sample name
#' @param bam_file BAM file path
#' @param reference_file Reference file path
#' @param snp_vcf SNP VCF path
#' @return Invisibly returns NULL after writing result files.
#' @noRd
save_analysis_results <- function(targets, segments, snp_table, qc_metrics,
                                  output_dir, sample_name, bam_file,
                                  reference_file, snp_vcf) {
  message("Saving results...")
  
  # Main CSV file
  data.table::fwrite(targets, file.path(output_dir, paste0(
    sample_name, ".jumble.csv"
  )), sep = ",")
  
  # Save SNP table
  if (!is.null(snp_table)) {
    snp_output_file <- file.path(output_dir, paste0(
      sample_name, ".jumble_snps.csv"
    ))
    data.table::fwrite(snp_table, snp_output_file, sep = ",")
  }
  
  # Save QC metrics
  qc_output_file <- file.path(output_dir, paste0(sample_name, ".qc.csv"))
  write_qc_metrics(qc_metrics, qc_output_file)
}

#' Export Analysis Files (CNR, CNS, SEG, GENES)
#'
#' @param targets Targets data.table
#' @param segments Segments data.table
#' @param output_dir Output directory
#' @param sample_name Sample name
#' @param reference Reference object (needed for annotation)
#' @param snp_table SNP table (needed for annotation)
#' @return Invisibly returns NULL after writing output files.
#' @noRd
export_analysis_files <- function(targets, segments, output_dir, sample_name, reference, snp_table) {
  allgenes <- reference_annotation_table(reference, "allgenes")
  if (!"gene" %in% names(targets)) {
    targets[, gene := ""]
  }

  # Export CNR
  cnr <- targets[!is.na(log2), .(
    chromosome = as.character(chromosome),
    start, end, gene,
    bed_name = if ("bed_name" %in% names(targets)) bed_name else "",
    depth = count,
    log2,
    weight = 1,
    gc, count, type
  )]
  cnr[gene == "", gene := "-"]
  data.table::fwrite(cnr, file.path(output_dir, paste0(sample_name, ".cnr")),
                     sep = "\t"
  )
  
  # Export CNS
  if (nrow(segments) > 0) {
    segments[, nbrOfLoci := as.integer(NA)]
    for (i in seq_len(nrow(segments))) {
      segments$nbrOfLoci[i] <- sum(targets$segment == i, na.rm = TRUE)
    }
    
    cns <- segments[, .(
      chromosome,
      start = start_pos,
      end = end_pos,
      band = if ("band" %in% names(segments)) ifelse(is.na(band) | band == "", "-", band) else "-",
      gene = ifelse(is.na(genes) | genes == "", "-", genes),
      log2 = round(mean, 3),
      depth = round(2^mean, 3),
      probes = nbrOfLoci,
      relevance = ifelse(is.na(relevance), "", relevance)
    )]
    # The allelic pass: heterozygous sites, their major allele ratio and imbalance, and what made each breakpoint
    seg_col <- function(name, missing) if (name %in% names(segments)) segments[[name]] else rep(missing, nrow(segments))
    cns[, `:=`(n_het = seg_col("n_het", NA_integer_), major_allele_ratio = seg_col("major_allele_ratio", NA_real_),
               allelic_imbalance = seg_col("allelic_imbalance", NA_real_), breakpoint_source = seg_col("bp_source", NA_character_),
               breakpoint_lo = seg_col("bp_lo", NA_real_), breakpoint_hi = seg_col("bp_hi", NA_real_))]
    data.table::fwrite(cns, file.path(output_dir, paste0(sample_name, ".cns")),
                       sep = "\t"
    )
  }
  
  # Export SEG
  if (nrow(segments) > 0) {
    seg <- segments[, .(
      ID = sample_name,
      chrom = chromosome,
      loc.start = start_pos,
      loc.end = end_pos,
      num.mark = nbrOfLoci,
      seg.mean = mean,
      C = as.numeric(NA)
    )]
    seg[, chrom := stringr::str_replace(chrom, "Y", "24")]
    seg[, chrom := stringr::str_replace(chrom, "X", "23")]
    seg[, chrom := as.numeric(chrom)]
    data.table::fwrite(seg, file.path(output_dir, paste0(
      sample_name, ".seg"
    )), sep = "\t")
  }
  
  # Export GENES
  tgt <- targets[is_target == TRUE]
  if (!is.null(allgenes) && nrow(tgt) > 0 && nrow(segments) > 0) {
    # Map segmented CBS mean to bins via coordinate overlap (nearest for edge cases)
    tgt[, seg_mean := as.numeric(NA)]
    seg_gr <- GenomicRanges::makeGRangesFromDataFrame(segments,
                seqnames.field = "chromosome", start.field = "start_pos", end.field = "end_pos")
    tgt_gr <- GenomicRanges::makeGRangesFromDataFrame(tgt,
                seqnames.field = "chromosome", start.field = "start", end.field = "end")
    seg_ov <- GenomicRanges::nearest(tgt_gr, seg_gr, select = "arbitrary", ignore.strand = TRUE)
    valid_seg <- !is.na(seg_ov)
    if (any(valid_seg)) {
      tgt[valid_seg, seg_mean := segments$mean[seg_ov[valid_seg]]]
    }
                 
    generanges <- GenomicRanges::makeGRangesFromDataFrame(allgenes,
                                                          seqnames.field = "Chromosome/scaffold name",
                                                          start.field = "Gene start (bp)", end.field = "Gene end (bp)")
    tranges <- GenomicRanges::makeGRangesFromDataFrame(tgt,
                                                       seqnames.field = "chromosome",
                                                       start.field = "start", end.field = "end")
    ov <- data.table::as.data.table(GenomicRanges::findOverlaps(generanges, tranges))
    
    if (nrow(ov) > 0) {
      mapped <- tgt[ov$subjectHits]
      mapped$gene_symbol <- allgenes$`Gene name`[ov$queryHits]
      mapped$gene_start <- allgenes$`Gene start (bp)`[ov$queryHits]
      mapped$gene_end <- allgenes$`Gene end (bp)`[ov$queryHits]
      
      safe_median <- function(x) if (length(x) == 0 || all(is.na(x))) as.numeric(NA) else median(x, na.rm = TRUE)
      safe_min <- function(x) if (length(x) == 0 || all(is.na(x))) as.numeric(NA) else min(x, na.rm = TRUE)
      safe_max <- function(x) if (length(x) == 0 || all(is.na(x))) as.numeric(NA) else max(x, na.rm = TRUE)
      
      gene_metrics <- mapped[, .(
        chromosome = chromosome[1],
        start = as.numeric(gene_start[1]),
        end = as.numeric(gene_end[1]),
        band = paste(unique(band[band != "" & band != "-"]), collapse = "-"),
        n_bins = as.integer(.N),
        exonic_bins = as.integer(sum(type == "exonic", na.rm = TRUE)),
        depth = as.integer(round(safe_median(count))),
        segments = as.integer(data.table::uniqueN(segment)),
        segmented_median = as.numeric(round(safe_median(2^seg_mean[if (any(type == "exonic", na.rm=TRUE)) type == "exonic" else TRUE]), 3)),
        segmented_min = as.numeric(round(safe_min(2^seg_mean[if (any(type == "exonic", na.rm=TRUE)) type == "exonic" else TRUE]), 3)),
        segmented_max = as.numeric(round(safe_max(2^seg_mean[if (any(type == "exonic", na.rm=TRUE)) type == "exonic" else TRUE]), 3)),
        segmented_armlevel = as.numeric(round(safe_median(2^long_median), 3)),
        smooth_maf = as.numeric(round(safe_median(local_snp_bg), 3))
      ), by = gene_symbol]
      data.table::setnames(gene_metrics, "gene_symbol", "gene")
      
      gene_metrics <- gene_metrics[gene != "" & !is.na(gene)]
      
      # Natively compute SNP metrics for gene table
      if (!is.null(snp_table) && nrow(snp_table) > 0) {
        gene_gr <- GenomicRanges::makeGRangesFromDataFrame(gene_metrics, seqnames.field = "chromosome", start.field = "start", end.field = "end")
        snps_sub <- snp_table[allele_ratio > .02 & allele_ratio < .98]
        snps_sub[, maf := 0.5 + abs(allele_ratio - 0.5)]
        snp_gr <- GenomicRanges::makeGRangesFromDataFrame(snps_sub, seqnames.field = "chromosome", start.field = "start", end.field = "end", ignore.strand=TRUE)
        
        snp_ov <- data.table::as.data.table(GenomicRanges::findOverlaps(gene_gr, snp_gr))
        if (nrow(snp_ov) > 0) {
          snp_merge <- data.table::data.table(g_idx = snp_ov$queryHits, maf = snps_sub$maf[snp_ov$subjectHits])
          snp_agg <- snp_merge[, .(snps = .N, maf = round(median(maf, na.rm = TRUE), 3)), by = g_idx]
          gene_metrics[, snps := 0]
          gene_metrics[, maf := as.numeric(NA)]
          gene_metrics[snp_agg$g_idx, snps := snp_agg$snps]
          gene_metrics[snp_agg$g_idx, maf := snp_agg$maf]
        } else {
          gene_metrics[, snps := 0]
          gene_metrics[, maf := as.numeric(NA)]
        }
      } else {
        gene_metrics[, snps := 0]
        gene_metrics[, maf := as.numeric(NA)]
      }
      
      # Order strictly by genomic location (factorizing chrom to avoid stringsort 1, 10, 2)
      chrom_levels <- c(as.character(1:22), "X", "Y")
      gene_metrics[, chr_factor := factor(gsub("chr", "", chromosome), levels = chrom_levels)]
      gene_metrics <- gene_metrics[order(chr_factor, start)]
      gene_metrics[, chr_factor := NULL]
      
      data.table::setcolorder(gene_metrics, c("gene", "chromosome", "start", "end", "band", "n_bins", "exonic_bins", "depth", "segments", "segmented_median", "segmented_min", "segmented_max", "segmented_armlevel", "snps", "maf", "smooth_maf"))
      
      data.table::fwrite(gene_metrics, file.path(output_dir, paste0(sample_name, ".genes.csv")), sep = ",")
    }
  }
}

#' Run Jumble Analysis
#'
#' Runs the complete Jumble analysis pipeline on a query sample.
#'
#' @param bam_file Path to the input BAM file.
#' @param reference_file Path to the reference RDS file.
#' @param output_dir Directory to save results.
#' @param snp_vcf Optional path to a VCF file with SNPs: a tumour VCF, or the germline VCF with the tumour genotyped
#'   at its sites, together with \code{normal_sample}.
#' @param normal_sample Optional name of the matched normal's column in \code{snp_vcf}; when given, SNP sites are
#'   classified from the normal (tumour-normal mode).
#' @param vcf_sample Optional exact name of the tumour's column in \code{snp_vcf}. Without it the tumour column is the
#'   only column; with \code{normal_sample} and two columns, the other one; otherwise the column matching the input's
#'   base name (extension removed) exactly, else by substring, else the column whose name the base name contains;
#'   when none or more than one column matches, or a named column is not in the VCF, the run stops. The column used
#'   is recorded in the manifest (\code{snp_vcf_sample}).
#' @param somatic_vcf Optional path to a VCF file with somatic variants. The tumour's column is the one the
#'   \code{##tumor_sample} header line names, else a column named \code{TUMOR}, else the only column, else the one
#'   matching the input's base name as for \code{snp_vcf}; otherwise the run stops. Records with more than one
#'   alternative allele are not used.
#' @param cores Number of cores (unused).
#' @param genome Genome build of the reference ("hg19" or "hg38"). The run stops if it differs from the build the
#'   reference records; for a reference that records none, it is the build used.
#' @param correction String indicating the method: "optim" (L1+TV, default) or "rlm" (Robust LM).
#' @param hrd_model_file Optional path to an RDS file holding a further model for the \code{hrd} slot: a
#'   \code{jumble_model} container (see \code{\link{read_jumble_model}}), a plain function of the feature
#'   data frame, or a fitted object evaluated through \code{predict()} (may need its fitting package). It is
#'   applied to the same features as JumbleHRD and written as \code{<sample>.custom_hrd.csv}, beside the bundled
#'   model's \code{<sample>.jumble_hrd.csv}.
#' @param tumour_fraction Optional externally supplied tumour DNA fraction between 0 and 1;
#'   the value is recorded in the QC table (`tumour_fraction`, `tumour_fraction_source = "external"`) and the
#'   manifest, and the feature-sweep row nearest to it is flagged (`at_supplied_fraction`).
#' @param exclude_long_fragments If \code{TRUE}, the count of fragments of up to 300 bp (\code{count_medium}) is
#'   the depth signal for the query and the reference samples, in place of the count of fragments up to 1,000 bp.
#'   \code{NULL} (default) follows the reference, which carries the choice made in \code{\link{build_reference}};
#'   a reference without one uses the count of fragments up to 1,000 bp. For count files made from consensus-read
#'   BAM files, where pairs longer than 300 bp can lose the aligner's proper-pair flag in stretches of the genome
#'   and are then not counted. Stops when the query or a reference sample holds no \code{count_medium}.
#' @param short_fragment_track If TRUE, also normalise the short-fragment count
#'   (fragments <= 150 bp) into \code{log2_short}. A research option, off by
#'   default; when off, \code{refmedian_short}, \code{rawLR_short} and
#'   \code{log2_short} are \code{NA}. The counts are unaffected.
#' @param prefix Optional prefix for the output file names; when given it replaces the name derived from the input
#'   file (\code{<prefix>.jumble.csv}, \code{<prefix>.png}, ...). The SNP VCF column is still matched on the input
#'   file name. Contributed by Sarath Murugan.
#' @param annotation_mode Annotation handling mode. "auto" uses embedded
#'   reference annotation when present and otherwise runs without annotation;
#'   "none" always runs without annotation; "embedded" requires embedded
#'   annotation in the reference.
#' @param gene_list Optional gene list: a data frame, or the path to a tab- or comma-separated file (see Details).
#'   Without one, no gene is labelled. Needs a reference with gene annotation.
#' @param hotspot_list Optional hotspot list: a data frame, or the path to a tab- or comma-separated file (see
#'   Details). Without one, no somatic variant is flagged.
#' @param ... Additional arguments.
#' @details
#' A gene list and a hotspot list can be supplied by the user.
#'
#' \strong{Gene list.} A table with a \code{symbol} column and, optionally, \code{ensembl_gene_id},
#' \code{previous_symbols} (separated by \code{|}, \code{;} or \code{,}) and \code{label} (letters, digits,
#' \code{_ . -}). A symbol is placed on the reference's gene annotation through its Ensembl gene id, else its
#' symbol, else a previous symbol. Listed genes whose exons a segment overlaps are written to the segment's
#' \code{relevance} column as \code{SYMBOL} or \code{SYMBOL|label}; the label is the list's, not a call made by
#' JumbleCNV. Listed genes are coloured and named in the plot, and their somatic variants labelled.
#'
#' \strong{Hotspot list.} Protein rows (\code{symbol}, \code{protein_start}, optionally \code{protein_end},
#' \code{consequence} = \code{missense} or \code{inframe}, optionally an Ensembl \code{transcript}) name a
#' variant in that gene (VEP \code{SYMBOL}) whose protein positions lie in the range and whose consequence is of
#' that class; when the row gives a transcript, the variant's annotated transcript must be it. Genomic rows
#' (\code{chromosome}, \code{start}, optionally \code{end}, \code{ref}, \code{alt}, on the genome of the input)
#' name the variant with that exact allele when ref and alt are given, otherwise any variant overlapping the window.
#' A named variant has \code{is_hotspot = TRUE} and the effect \code{hotspot}.
#'
#' The run manifest records each list's file name and md5 checksum.
#' @return A list containing results (targets, segments, manifest, variability, hrd).
#' @importFrom data.table fread fwrite
#' @importFrom ggplot2 ggsave
#' @examples
#' testdata_dir <- system.file("testdata", package = "JumbleCNV")
#' out_dir <- tempfile("jumble-example-")
#' dir.create(out_dir)
#' 
#' results <- run_jumble(
#'   bam_file = file.path(
#'     testdata_dir,
#'     "gene_panel",
#'     "samples",
#'     "test_sample_1.counts.RDS"
#'   ),
#'   reference_file = file.path(testdata_dir, "gene_panel", "reference.RDS"),
#'   snp_vcf = file.path(
#'     testdata_dir,
#'     "gene_panel",
#'     "samples",
#'     "test_sample_1.vcf.gz"
#'   ),
#'   output_dir = out_dir,
#'   annotation_mode = "none"
#' )
#' names(results)
#' @export
run_jumble <- function(bam_file, reference_file, output_dir = ".",
                       snp_vcf = NULL, somatic_vcf = NULL, cores = 1,
                       genome = NULL, correction = "optim", hrd_model_file = NULL,
                       tumour_fraction = NULL, normal_sample = NULL, vcf_sample = NULL,
                       exclude_long_fragments = NULL, short_fragment_track = FALSE, annotation_mode = "auto",
                       prefix = NULL, gene_list = NULL, hotspot_list = NULL, ...) {
  unused <- list(...)
  if (length(unused)) {
    nm <- names(unused)
    if (is.null(nm)) nm <- rep("", length(unused))
    nm[!nzchar(nm)] <- "(unnamed)"
    warning("Arguments not used by run_jumble(): ", paste(nm, collapse = ", "), call. = FALSE)
  }
  correction <- match.arg(correction, c("optim", "rlm"))
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  gene_list_table <- read_gene_list(gene_list)
  hotspot_table <- read_hotspot_list(hotspot_list)
  
  hrd_model <- load_model_file(hrd_model_file, "hrd_model_file", slots = "hrd", legacy_ok = TRUE)
  if (!is.null(tumour_fraction) && (!is.numeric(tumour_fraction) || length(tumour_fraction) != 1 || is.na(tumour_fraction) ||
                                    tumour_fraction < 0 || tumour_fraction > 1)) {
    stop("tumour_fraction must be a single number in [0, 1]", call. = FALSE)
  }
  
  # 1. Load Reference
  reference <- load_reference_data(reference_file, annotation_mode = annotation_mode)
  if (!is.null(genome)) {
    if (!is.null(reference$genome) && !identical(genome, reference$genome)) {
      stop("genome = \"", genome, "\" differs from the reference's build (", reference$genome, ").", call. = FALSE)
    }
    reference$genome <- genome
  }
  gene_table <- resolve_gene_list(gene_list_table, reference_annotation_table(reference, "allgenes"))
  
  # 2. Load or Generate Counts
  message("Generating counts for query sample...")
  counts <- load_or_generate_counts(bam_file, reference, output_dir)
  if (is.null(exclude_long_fragments)) exclude_long_fragments <- isTRUE(reference$exclude_long_fragments)
  if (isTRUE(exclude_long_fragments)) {
    require_medium_counts(list(counts), "query counts")
    require_medium_counts(reference$allcounts, "reference samples")
  }
  
  # 3. Leave-Me-Out: Check if test sample exists in reference by counting data
  if (!is.null(reference$allcounts)) {
    match_idx <- integer(0)
    for (i in seq_along(reference$allcounts)) {
      if (isTRUE(all.equal(counts$count, reference$allcounts[[i]]$count)) &&
          isTRUE(all.equal(counts$count_short, reference$allcounts[[i]]$count_short))) {
        match_idx <- c(match_idx, i)
      }
    }
    if (length(match_idx) > 0) {
      if (length(match_idx) == length(reference$allcounts)) {
        stop("The query's counts are those of every reference sample; the reference must hold samples other than the query.",
             call. = FALSE)
      }
      message("Test sample matched in reference. Excluding it before PCA...")
      reference$allcounts <- reference$allcounts[-match_idx]
      reference$samples <- reference$samples[-match_idx]
    }
    if (length(reference$allcounts) < 2) {
      stop(sprintf("The reference holds %d sample(s) other than the query; normalisation needs at least two.",
                   length(reference$allcounts)), call. = FALSE)
    }
  }

  if (exclude_long_fragments) {
    message("Using count_medium (<=300bp fragments) as main depth signal.")
  }
  
  # 4. Reference PCA
  message("Computing reference PCA...")
  if (isTRUE(short_fragment_track)) {
    message("Normalising the short-fragment track (research option).")
  }
  ref_pca <- compute_reference_pca(reference, exclude_long_fragments = exclude_long_fragments,
                                   short_fragment_track = short_fragment_track)

  # 5. Prepare targets and add annotations
  targets <- prepare_targets(reference, counts, bam_file, exclude_long_fragments = exclude_long_fragments)

  targets <- add_gene_annotations(targets, reference)
  targets <- add_cytoband_annotations(targets, reference)
  targets <- add_exon_annotations(targets, reference)
  targets <- define_backbone(targets)
  
  # Save all targets before processing
  alltargets <- data.table::copy(targets)
  
  # 6. Process SNPs
  snp_table <- NULL
  snp_vcf_sample <- NA_character_
  sample_name <- sub("\\.(counts\\.RDS|counts\\.tsv(\\.gz)?|bam)$", "", basename(bam_file), ignore.case = TRUE)
  input_name <- sample_name
  if (!is.null(snp_vcf)) {
    if (!file.exists(snp_vcf)) stop("SNP VCF not found: ", snp_vcf, call. = FALSE)
    message("Processing SNPs from VCF...")
    snp_table <- process_snps(snp_vcf, targets, sample_name = sample_name, normal_sample = normal_sample,
                              vcf_sample = vcf_sample)
    if (!is.null(snp_table)) snp_vcf_sample <- attr(snp_table, "vcf_sample")
    if (!is.null(snp_table) && nrow(snp_table) > 0) snp_table <- classify_snp_sites(snp_table)
  }
  # Sex from the heterozygous sites, needed before segmentation (X enters the allelic pass for a female sample)
  sex_from_snps <- if (!is.null(snp_table) && nrow(snp_table) > 0) {
    infer_sex_from_het(snp_table$site_class == "het", snp_table, targets)
  } else NA_character_
  
  # 7. Normalize
  message("Normalizing...")
  targets <- normalize_sample(targets, ref_pca, correction)
  fitted_components <- attr(targets, "fitted_components")
  
  # Apply X chromosome correction (targeted references only)
  targets <- apply_x_chromosome_correction(targets, is_wgs_reference(reference))
  
  # 8. Segment: the log ratios, and the allelic imbalance of the heterozygous sites (docs/METHODS.md 5.3)
  seg_result <- perform_segmentation(targets, reference, alltargets, snp_table = snp_table, sex = sex_from_snps,
                                     gene_table = gene_table)
  targets <- seg_result$targets
  segments <- seg_result$segments
  allelic <- seg_result$allelic
  
  # Determine the output name: the prefix when given, otherwise the input file's base name
  if (!is.null(prefix) && nzchar(prefix)) {
    sample_name <- prefix
  } else {
    sample_name <- basename(bam_file)
    sample_name <- sub("\\.counts\\.RDS$", "", sample_name, ignore.case = TRUE)
    sample_name <- sub("\\.bam$", "", sample_name, ignore.case = TRUE)
  }
  
  # 9. Allele ratios and the local germline background on the target bins
  targets <- compute_maf_and_background(targets, snp_table, reference)
  # 9a. Within-arm copy-number variability (docs/METHODS.md 6.5): no SNPs, models or fraction needed
  variability <- compute_cn_variability(targets, genome = if (!is.null(reference$genome)) reference$genome else "hg19")
  
  # 9b. Process Somatic VCF
  somatic <- NULL
  if (!is.null(somatic_vcf)) {
    use_genome <- if (!is.null(reference$genome)) reference$genome else "hg19"
    somatic <- process_somatic_vcf(somatic_vcf, reference, genome = use_genome, hotspot_list = hotspot_table,
                                   sample_name = input_name)
  }
  
  # 10. Compute QC Metrics
  snp_mode <- if (!is.null(snp_table)) snp_mode_of(snp_table) else NA_character_
  snp_input <- if (!is.null(snp_table)) snp_input_of(snp_table) else NA_character_
  
  qc_metrics <- compute_qc_metrics(
    targets = targets,
    bam_file = bam_file,
    reference_file = reference_file,
    snp_vcf = snp_vcf,
    somatic_vcf = somatic_vcf,
    sample_name = sample_name,
    fitted_components = if (is.null(fitted_components)) NA_integer_ else fitted_components
  )
  
  # 10b. Externally supplied tumour DNA fraction
  qc_metrics[, `:=`(tumour_fraction = if (is.null(tumour_fraction)) NA_real_ else tumour_fraction,
                    tumour_fraction_source = if (is.null(tumour_fraction)) NA_character_ else "external",
                    snp_mode = snp_mode, snp_input = snp_input,
                    allele_overdispersion = if (is.null(allelic)) NA_real_ else round(allelic$phi, 2),
                    allelic_breakpoints = if (is.null(allelic)) NA_integer_ else as.integer(allelic$n_breakpoints),
                    sex_from_snps = sex_from_snps)]
  if (!is.null(snp_table) && nrow(snp_table) > 0 && "bin" %in% names(snp_table)) {
    snp_table[, segment := targets$segment[bin]]
  }
  data.table::fwrite(variability, file.path(output_dir, paste0(sample_name, ".cn_variability.csv")))
  # 10c. JumbleHRD over the sweep of assumed fractions and the cancer types (R/hrd_model.R); no state is assigned
  mark_supplied <- function(tab) {
    tab[, at_supplied_fraction := FALSE]
    if (!is.null(tumour_fraction)) tab[which.min(abs(fraction - tumour_fraction)), at_supplied_fraction := TRUE]
    tab
  }
  hrd_table <- mark_supplied(compute_jumble_hrd(variability))
  data.table::fwrite(hrd_table, file.path(output_dir, paste0(sample_name, ".jumble_hrd.csv")))
  # A model supplied through hrd_model_file is applied to the same features and written beside it
  custom_hrd <- compute_custom_hrd(variability, hrd_model)
  if (!is.null(custom_hrd)) {
    data.table::fwrite(mark_supplied(custom_hrd), file.path(output_dir, paste0(sample_name, ".custom_hrd.csv")))
  }

  # 11. Plot
  generate_plots(targets, segments, reference, output_dir, sample_name,
                 snp_table, somatic, qc_metrics, hrd_table = hrd_table, variability = variability,
                 gene_table = gene_table)
  
  # 12. Save Results
  save_analysis_results(targets, segments, snp_table, qc_metrics,
                        output_dir, sample_name, bam_file,
                        reference_file, snp_vcf)
  
  export_analysis_files(targets, segments, output_dir, sample_name, reference, snp_table)

  # 13. Run manifest (versions, inputs by base name and digest, bin-definition digests, parameters)
  manifest <- build_run_manifest(sample_name, bam_file, reference_file, reference, counts, snp_vcf, somatic_vcf,
                                 correction, exclude_long_fragments, hrd_model_file, annotation_mode,
                                 hrd_model,
                                 tumour_fraction, normal_sample, snp_mode,
                                 short_fragment_track = short_fragment_track, snp_vcf_sample = snp_vcf_sample,
                                 snp_input = snp_input, gene_list = gene_list, hotspot_list = hotspot_list)
  write_run_manifest(manifest, output_dir, sample_name)
  
  message("Done.")
  invisible(list(targets = targets, segments = segments, manifest = manifest, variability = variability,
                 hrd = hrd_table))
}
