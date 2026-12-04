#' Extract Base Somatic Variants and Allele Metrics
#'
#' Extracts chromosome, position, reference, and alternate alleles from a VCF, 
#' and reads the allele fraction (AF), the supporting reads (AO) and the depth (DP). A value the VCF does not
#' report stays missing.
#'
#' @param vcf A VCF object.
#' @param tumor_idx Integer indicating the column index of the tumor sample.
#' @return A data.table containing unannotated somatic variants, one row per record, with the attribute
#'   \code{counts_reported}; \code{NULL} when the VCF has neither an allele fraction nor read counts.
#' @importFrom SummarizedExperiment rowRanges
#' @importFrom GenomicRanges seqnames start end
#' @importFrom VariantAnnotation geno
#' @importFrom data.table data.table set :=
#' @noRd
extract_base_variants <- function(vcf, tumor_idx) {
  r <- SummarizedExperiment::rowRanges(vcf)
  g <- VariantAnnotation::geno(vcf)
  samples <- colnames(vcf)
  
  # Initialize base data.table
  somatic <- data.table::data.table(
    chromosome = gsub("^chr", "", as.character(GenomicRanges::seqnames(r))),
    start = GenomicRanges::start(r),
    end = GenomicRanges::end(r),
    REF = as.character(r$REF),
    ALT = as.character(unlist(lapply(r$ALT, function(x) as.character(x)[1])))
  )
  
  first_num <- function(dat) {
    if (is.list(dat)) vapply(dat, function(x) if (length(x) > 0) as.numeric(x[1]) else NA_real_, numeric(1)) else as.numeric(dat)
  }
  # Read counts of the reference and the first alternative allele: AD, else RO and AO
  ref_n <- alt_n <- depth_n <- NULL
  if (!is.null(g$AD)) {
    ad_dat <- g$AD[, tumor_idx]
    ref_n <- vapply(ad_dat, function(x) if (length(x) >= 2) as.numeric(x[1]) else NA_real_, numeric(1))
    alt_n <- vapply(ad_dat, function(x) if (length(x) >= 2) as.numeric(x[2]) else NA_real_, numeric(1))
    depth_n <- vapply(ad_dat, function(x) if (length(x) >= 2 && !is.na(x[2])) sum(x, na.rm = TRUE) else NA_real_, numeric(1))
  } else if (!is.null(g$RO) && !is.null(g$AO)) {
    ref_n <- first_num(g$RO[, tumor_idx])
    alt_n <- first_num(g$AO[, tumor_idx])
    depth_n <- ref_n + alt_n
  }

  # Allele fraction: the VAF field, else the AF field, else from the read counts. Without any of them the VCF
  # carries no allele fraction and none is made up.
  if (!is.null(g$VAF)) {
    somatic$AF <- first_num(g$VAF[, tumor_idx])
  } else if (!is.null(g$AF)) {
    somatic$AF <- first_num(g$AF[, tumor_idx])
  } else if (!is.null(alt_n)) {
    somatic$AF <- ifelse(!is.na(depth_n) & (ref_n + alt_n) > 0, alt_n / (ref_n + alt_n), NA_real_)
  } else {
    return(NULL)
  }

  # Supporting reads and depth: the read counts, else the AF and DP fields, else missing
  if (!is.null(alt_n)) {
    somatic$AO <- alt_n
    somatic$DP <- depth_n
  } else if (!is.null(g$DP)) {
    dp_val <- if (length(dim(g$DP)) == 3 && tumor_idx <= dim(g$DP)[2]) {
      dp_slice <- g$DP[, tumor_idx, ]
      if (is.matrix(dp_slice)) rowSums(dp_slice, na.rm = TRUE) else sum(dp_slice, na.rm = TRUE)
    } else {
      dp_raw <- as.numeric(g$DP)
      if (length(dp_raw) == nrow(somatic) * length(samples)) {
        matrix(dp_raw, nrow = nrow(somatic), ncol = length(samples))[, tumor_idx]
      } else if (length(dp_raw) == nrow(somatic)) {
        dp_raw
      } else {
        rep(NA_real_, nrow(somatic))
      }
    }
    somatic$DP <- dp_val
    somatic$AO <- round(somatic$AF * somatic$DP)
  } else {
    somatic$AO <- NA_real_
    somatic$DP <- NA_real_
  }
  data.table::setattr(somatic, "counts_reported", !is.null(alt_n) || !is.null(g$DP))

  return(somatic)
}

#' Parse VEP CSQ Annotations
#'
#' Parses the CSQ string from the VCF INFO column for a subset of variants.
#'
#' @param vcf A VCF object.
#' @param keep_mask Logical vector indicating which rows to process.
#' @return A data.table containing the parsed CSQ columns.
#' @importFrom VariantAnnotation info header
#' @importFrom data.table data.table set
#' @noRd
parse_vep_csq <- function(vcf, keep_mask) {
  vcf_header_info <- VariantAnnotation::info(VariantAnnotation::header(vcf))
  csq_desc <- if ("CSQ" %in% rownames(vcf_header_info)) vcf_header_info$Description[rownames(vcf_header_info) == "CSQ"] else character(0)
  
  n_rows <- sum(keep_mask)
  cols <- c("SYMBOL", "Consequence", "Protein_position", "CANONICAL", "IMPACT", "CLIN_SIG", "Amino_acids", "MAX_AF", "Feature")
  res <- data.table::data.table(matrix(NA_character_, nrow = n_rows, ncol = length(cols)))
  names(res) <- cols
  
  if (length(csq_desc) == 0 || n_rows == 0) {
    # Fallback: try INFO/GENE and INFO/EFFECT when VEP CSQ is absent
    if (n_rows > 0) {
      info_data <- VariantAnnotation::info(vcf)
      if ("GENE" %in% names(info_data)) {
        res$SYMBOL <- as.character(info_data$GENE[keep_mask])
      }
      if ("EFFECT" %in% names(info_data)) {
        effects <- as.character(info_data$EFFECT[keep_mask])
        # Parse "Missense_p.G245S" -> Consequence + Amino_acids + Protein_position
        parts <- strsplit(effects, "_p\\.")
        res$Consequence <- vapply(parts, function(x) {
          ct <- x[1]
          ct <- gsub("Missense", "missense_variant", ct)
          ct <- gsub("Frameshift", "frameshift_variant", ct)
          ct <- gsub("Nonsense", "stop_gained", ct)
          ct <- gsub("Splice", "splice_region_variant", ct)
          ct <- gsub("Synonymous", "synonymous_variant", ct)
          ct
        }, character(1))
        res$IMPACT <- ifelse(grepl("frameshift|stop_gained", res$Consequence), "HIGH",
                      ifelse(grepl("missense", res$Consequence), "MODERATE",
                      ifelse(grepl("splice", res$Consequence), "LOW", "MODIFIER")))
        res$CANONICAL <- "YES"
        # Extract amino acids and protein position
        pchanges <- vapply(parts, function(x) if (length(x) >= 2) x[2] else "", character(1))
        aa_matches <- regmatches(pchanges, regexec("^([A-Z*])(\\d+)(.*)", pchanges))
        res$Protein_position <- vapply(aa_matches, function(m) if (length(m) == 4) m[3] else "", character(1))
        res$Amino_acids <- vapply(aa_matches, function(m) if (length(m) == 4) paste0(m[2], "/", m[4]) else "", character(1))
      }
      if ("CLINVAR" %in% names(info_data)) {
        res$CLIN_SIG <- as.character(info_data$CLINVAR[keep_mask])
      }
    }
    return(res)
  }
  
  csq_format <- sub(".*Format: ", "", csq_desc)
  csq_fields <- strsplit(csq_format, "\\|")[[1]]
  
  csq_data <- VariantAnnotation::info(vcf)$CSQ
  if (length(csq_data) != length(keep_mask)) {
    warning("Length mismatch between VCF info and Rows. CSQ parsing may be misaligned.")
    return(res)
  }
  
  csq_data <- csq_data[keep_mask]
  
  idx <- vapply(cols, function(x) which(csq_fields == x)[1], integer(1)) # Named vector of indices
  
  parsed_csq <- lapply(csq_data, function(csq_strings) {
    if (length(csq_strings) == 0) return(as.list(stats::setNames(rep("", length(cols)), cols)))
    
    parsed_list <- strsplit(csq_strings, "\\|")
    is_canonical <- vapply(parsed_list, function(x) if (!is.na(idx["CANONICAL"]) && length(x) >= idx["CANONICAL"]) x[idx["CANONICAL"]] == "YES" else FALSE, logical(1))
    
    sel_idx <- if (any(is_canonical)) which(is_canonical)[1] else 1
    sel <- parsed_list[[sel_idx]]
    
    lapply(idx, function(i) if (!is.na(i) && length(sel) >= i) sel[i] else "")
  })
  
  for (col in cols) {
    data.table::set(res, j = col, value = vapply(parsed_csq, function(x) x[[col]], character(1)))
  }
  
  return(res)
}

#' Flag Listed Hotspots and Classify Variant Effects
#'
#' Flags the variants a user-supplied hotspot list names (`match_hotspots()`) and classifies their impact.
#'
#' @param somatic A filtered, CSQ-annotated somatic data.table.
#' @param hotspot_list Output of `read_hotspot_list()`, or `NULL` (nothing is flagged).
#' @return The mutated data.table with `is_hotspot` and `effect` columns.
#' @importFrom data.table :=
#' @noRd
annotate_hotspots <- function(somatic, hotspot_list = NULL) {
  if (nrow(somatic) == 0) return(somatic)

  somatic[, is_hotspot := match_hotspots(somatic, hotspot_list)]

  somatic[, effect := NA_character_]
  ix <- (somatic$CANONICAL == "YES" | !is.na(somatic$SYMBOL))
  if (!all(is.na(somatic$IMPACT))) {
    somatic[ix & IMPACT == "MODERATE", effect := "uncertain"]
    somatic[ix & IMPACT == "HIGH", effect := "high-impact"]
  }
  if (!all(is.na(somatic$CLIN_SIG))) {
    somatic[ix & grepl("pathogenic", CLIN_SIG), effect := "high-impact"]
  }
  somatic[is_hotspot == TRUE, effect := "hotspot"]
  return(somatic)
}

#' The tumour's column of a somatic VCF
#'
#' The column the `##tumor_sample` header line names (Mutect2), else a column named `TUMOR`, else the only column,
#' else the column matching the sample name (`sample_column_index()`). Stops when none of these decides.
#' @param vcf A VCF object.
#' @param sample_name The input's base name, or `NULL`.
#' @param named The value of the `##tumor_sample` header line, or `NA`.
#' @return The column's index.
#' @noRd
somatic_tumour_column <- function(vcf, sample_name = NULL, named = NA_character_) {
  samples <- colnames(vcf)
  if (!is.na(named) && sum(samples == named) == 1) return(which(samples == named))
  if (sum(toupper(samples) == "TUMOR") == 1) return(which(toupper(samples) == "TUMOR"))
  if (length(samples) == 1) return(1L)
  m <- sample_column_index(samples, sample_name)
  if (is.na(m$ix)) {
    stop("The somatic VCF has ", length(samples), " sample columns and the tumour's cannot be chosen: no ##tumor_sample ",
         "header line names one, no column is named TUMOR, and ", m$why, ".", call. = FALSE)
  }
  m$ix
}

#' The value of a `##key=value` line in a VCF header
#'
#' Reads the header of a plain or (b)gzipped VCF up to the `#CHROM` line.
#' @return A character scalar, `NA` when the header has no such line.
#' @noRd
vcf_header_value <- function(vcf_file, key) {
  con <- gzfile(vcf_file, "r")
  on.exit(close(con))
  prefix <- paste0("##", key, "=")
  repeat {
    lines <- readLines(con, n = 1000L, warn = FALSE)
    if (!length(lines)) return(NA_character_)
    hit <- lines[startsWith(lines, prefix)]
    if (length(hit)) return(trimws(substring(hit[1], nchar(prefix) + 1L)))
    if (!all(startsWith(lines, "##"))) return(NA_character_)
  }
}

#' Map Somatic Variants to Reference Bins
#'
#' @param somatic A processed data.table of somatic variants.
#' @param reference The Jumble reference object containing `$ranges`.
#' @return The data.table with an appended `bin` column.
#' @importFrom GenomicRanges GRanges findOverlaps
#' @importFrom IRanges IRanges
#' @importFrom S4Vectors subjectHits queryHits
#' @importFrom data.table :=
#' @noRd
map_variants_to_bins <- function(somatic, reference) {
  if (!is.null(reference$ranges) && nrow(somatic) > 0) {
    som_gr <- GenomicRanges::GRanges(
      seqnames = somatic$chromosome,
      ranges = IRanges::IRanges(start = somatic$start, end = somatic$end)
    )

    # Harmonise chromosome naming to match somatic (bare names, no "chr" prefix)
    ref_gr <- reference$ranges
    ref_chroms <- as.character(GenomeInfoDb::seqnames(ref_gr))
    if (any(grepl("^chr", ref_chroms))) {
      GenomeInfoDb::seqlevelsStyle(ref_gr) <- "NCBI"
    }

    ol <- suppressWarnings(
      GenomicRanges::findOverlaps(ref_gr, som_gr)
    )

    somatic[, bin := NA_integer_]
    somatic[S4Vectors::subjectHits(ol), bin := S4Vectors::queryHits(ol)]
  } else {
    somatic[, bin := NA_integer_]
  }
  return(somatic)
}

#' Process Somatic VCF
#'
#' Parses a somatic VCF file, extracts allele depths, annotates with VEP CSQ fields, flags the variants a hotspot
#' list names, and maps variants to reference bins.
#'
#' @param vcf_file Path to the somatic VCF file.
#' @param reference The Jumble reference object (containing $ranges).
#' @param genome Genome build version ("hg19" or "hg38").
#' @param hotspot_list Output of `read_hotspot_list()`, or `NULL`.
#' @param sample_name The input's base name, matched to the column names when nothing else marks the tumour's.
#' @return A data.table with somatic mutations (chromosome, start, AF, bin), or NULL on failure.
#' @importFrom VariantAnnotation readVcf
#' @noRd
process_somatic_vcf <- function(vcf_file, reference, genome = "hg19", hotspot_list = NULL, sample_name = NULL) {
  if (is.null(vcf_file) || !file.exists(vcf_file)) {
    warning("Somatic VCF file not found or NULL.")
    return(NULL)
  }
  message("Processing somatic VCF: ", vcf_file, " (Genome: ", genome, ")")

  vcf <- tryCatch({
    suppressWarnings(VariantAnnotation::readVcf(vcf_file))
  }, error = function(e) {
    warning("Failed to read VCF: ", e$message)
    return(NULL)
  })

  if (is.null(vcf) || length(vcf) == 0) return(NULL)

  # The tumour's column
  tumor_idx <- somatic_tumour_column(vcf, sample_name, vcf_header_value(vcf_file, "tumor_sample"))

  # 1. Extract Base Data
  somatic <- extract_base_variants(vcf, tumor_idx)
  if (is.null(somatic)) {
    warning("Somatic VCF ignored: it has no allele fraction (VAF or AF) and no read counts (AD, or RO and AO) to compute one from.")
    return(NULL)
  }

  # 2. Filter: a record needs one alternative allele, an allele fraction and, where the VCF reports read counts, at
  # least 5 supporting reads
  keep_mask <- !is.na(somatic$AF) & S4Vectors::elementNROWS(SummarizedExperiment::rowRanges(vcf)$ALT) == 1
  if (isTRUE(attr(somatic, "counts_reported"))) keep_mask <- keep_mask & !is.na(somatic$AO) & somatic$AO >= 5
  somatic <- somatic[keep_mask]

  # 3. Parse VEP Annotations for Kept Rows
  csq_dt <- parse_vep_csq(vcf, keep_mask)
  somatic <- cbind(somatic, csq_dt)

  # 3.5 Population frequency filter
  if ("MAX_AF" %in% names(somatic)) {
    pop_af <- suppressWarnings(as.numeric(somatic$MAX_AF))
    pop_af[is.na(pop_af)] <- 0
    somatic <- somatic[pop_af == 0]
  }

  # 4. Listed hotspots and effects
  somatic <- annotate_hotspots(somatic, hotspot_list)

  # 5. Map to Bins
  somatic <- map_variants_to_bins(somatic, reference)

  return(somatic)
}