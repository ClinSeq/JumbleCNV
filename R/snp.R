#' Column of a VCF matching a sample name
#'
#' The column whose name equals the sample name, else the one whose name contains it, else the one whose name it
#' contains. The first of these three levels with any match decides; more than one match there is no match.
#'
#' @param vcf_names Column names of the VCF.
#' @param sample_name The sample name, or `NULL`.
#' @return A list: `ix` (the column's index, `NA` when none), `how` (the level matched) and `why` (why none).
#' @noRd
sample_column_index <- function(vcf_names, sample_name) {
  if (is.null(sample_name) || is.na(sample_name) || !nzchar(sample_name)) {
    return(list(ix = NA_integer_, why = "no sample name to match"))
  }
  levels <- list(exactly = vcf_names == sample_name,
                 `by substring` = grepl(sample_name, vcf_names, fixed = TRUE),
                 `by reverse substring` = vapply(vcf_names, function(vn) grepl(vn, sample_name, fixed = TRUE), logical(1)))
  for (lv in names(levels)) {
    hit <- which(levels[[lv]])
    if (length(hit) == 1) return(list(ix = hit, how = lv))
    if (length(hit) > 1) {
      return(list(ix = NA_integer_, why = sprintf("%d columns match the sample name '%s' %s", length(hit), sample_name, lv)))
    }
  }
  list(ix = NA_integer_, why = sprintf("no column matches the sample name '%s'", sample_name))
}

#' Match and Subset VCF by Sample Name
#'
#' Selects the tumour's column of a multi-sample VCF by `sample_column_index()`, and stops when no single column
#' matches.
#'
#' @param vcf A VCF object.
#' @param sample_name Optional string representing the sample name to find.
#' @return A VCF object subsetted to a single sample column.
#' @noRd
match_vcf_sample <- function(vcf, sample_name = NULL) {
  vcf_names <- colnames(vcf)
  if (length(vcf_names) <= 1) return(vcf)
  m <- sample_column_index(vcf_names, sample_name)
  if (is.na(m$ix)) {
    stop("The SNP VCF has ", length(vcf_names), " sample columns and the tumour's cannot be chosen: ", m$why,
         ". Name the tumour's column with vcf_sample, and the matched normal's with normal_sample.", call. = FALSE)
  }
  message("Matched VCF sample column '", vcf_names[m$ix], "' to sample '", sample_name, "' ", m$how)
  vcf[, m$ix]
}

#' Extract and Filter SNP Table from VCF
#'
#' Filters a VCF for biallelic single-base substitutions and constructs a data.table containing allele depths, calculating allele
#' ratios. The first sample column is the tumour. A second column, when present, is the matched normal:
#' its depths and genotype are carried as `normal_RD`, `normal_AD`, `normal_DP`, `normal_GT`. A
#' population allele frequency is carried as `population_af` when the VCF holds one (`POPAF` of Mutect2, stored as
#' the negative log10 frequency, or `MAX_AF` or `gnomAD_AF` in VEP's `CSQ` field); otherwise `NA`.
#'
#' @param vcf A VCF object with one (tumour) or two (tumour, normal) sample columns.
#' @return A processed data.table containing SNP information.
#' @importFrom VariantAnnotation alt ref geno
#' @importFrom SummarizedExperiment rowRanges
#' @importFrom S4Vectors elementNROWS
#' @importFrom GenomeInfoDb seqnames
#' @importFrom stringr str_remove str_detect str_length
#' @importFrom data.table data.table as.data.table :=
#' @noRd
extract_snp_table <- function(vcf) {
  # 1. Filter for biallelic sites with exactly 2 AD values (REF + ALT)
  n_alt <- elementNROWS(alt(vcf))
  ad_first <- geno(vcf)$AD
  ad_first <- if (is.matrix(ad_first)) ad_first[, 1] else ad_first
  ad_len <- elementNROWS(ad_first)
  vcf <- vcf[n_alt == 1 & ad_len == 2]
  # SNP evidence is single-base substitutions only: A, C, G or T in both alleles
  snv <- grepl("^[ACGT]$", as.character(ref(vcf))) & grepl("^[ACGT]$", as.character(unlist(alt(vcf))))
  vcf <- vcf[snv]
  
  sample_colname <- colnames(vcf)
  g <- geno(vcf)
  rr <- rowRanges(vcf)
  
  # 2. Extract genomic coordinates
  chroms <- as.character(seqnames(rr))
  chroms <- str_remove(chroms, "^chr")
  
  snp_table <- data.table(
    sample = sample_colname[1],
    id = names(rr),
    chromosome = chroms,
    start = start(rr),
    end = end(rr)
  )
  
  # 3. Extract alleles
  snp_table$ref_allele <- as.character(ref(vcf))
  snp_table$alt_allele <- as.character(unlist(alt(vcf)))
  snp_table$n_alt_alleles <- 1 
  
  # 4. Substitution type
  snp_table[, type := paste0(ref_allele, ">", alt_allele)]
  
  # 5. Get read counts and calculate ratios (first column: tumour)
  ad_list <- g$AD[, 1]
  snp_table$RD <- vapply(ad_list, function(x) as.integer(x[[1]]), integer(1))
  snp_table$AD <- vapply(ad_list, function(x) as.integer(x[[2]]), integer(1))
  snp_table[, sample := sample_colname[1]]
  
  snp_table[, DP := AD + RD]
  snp_table[, logDP := log2(DP)]
  
  raw_allele_ratio <- round(snp_table$AD / snp_table$DP, 4)
  raw_allele_ratio[is.nan(raw_allele_ratio)] <- 0
  snp_table$allele_ratio <- raw_allele_ratio
  
  snp_table[, snp := paste(id, ref_allele, alt_allele)]

  # 6. Matched normal (second column), when present
  if (ncol(vcf) >= 2) {
    ad_n <- g$AD[, 2]
    snp_table$normal_RD <- vapply(ad_n, function(x) if (length(x) >= 2 && !is.na(x[[1]])) as.integer(x[[1]]) else NA_integer_, integer(1))
    snp_table$normal_AD <- vapply(ad_n, function(x) if (length(x) >= 2 && !is.na(x[[2]])) as.integer(x[[2]]) else NA_integer_, integer(1))
    snp_table[, normal_DP := normal_AD + normal_RD]
    snp_table$normal_GT <- if (!is.null(g$GT)) as.character(g$GT[, 2]) else NA_character_
  }

  # 7. Population allele frequency, when the VCF carries one
  snp_table$population_af <- extract_population_af(vcf)
  
  return(snp_table)
}

#' Population allele frequency from a VCF's INFO field
#'
#' Reads Mutect2's `POPAF` (negative log10 of the population allele frequency of the alternate allele) or VEP's
#' `MAX_AF` or `gnomAD_AF` inside `CSQ`. Returns `NA` where none is present.
#' @param vcf A VCF object already filtered to biallelic sites.
#' @return Numeric vector, one value per row.
#' @importFrom VariantAnnotation info header
#' @noRd
extract_population_af <- function(vcf) {
  n <- nrow(vcf)
  out <- rep(NA_real_, n)
  if (n == 0) return(out)
  inf <- tryCatch(info(vcf), error = function(e) NULL)
  if (is.null(inf)) return(out)
  first_num <- function(v) {
    if (is.numeric(v)) return(as.numeric(v))
    vapply(as.list(v), function(x) if (length(x) && !is.na(x[[1]])) as.numeric(x[[1]]) else NA_real_, numeric(1))
  }
  first_chr <- function(v, i) {
    x <- if (is.character(v)) v[i] else as.character(unlist(as.list(v)[[i]]))
    if (!length(x)) NA_character_ else x[1]
  }
  if ("POPAF" %in% names(inf)) {
    v <- first_num(inf$POPAF)
    out <- 10^(-v)
    out[!is.finite(out)] <- NA_real_
    return(out)
  }
  if ("CSQ" %in% names(inf)) {
    desc <- tryCatch(info(header(vcf))["CSQ", "Description"], error = function(e) NA_character_)
    if (!is.na(desc) && grepl("Format:", desc)) {
      fields <- strsplit(sub(".*Format: *", "", desc), "\\|")[[1]]
      fields <- gsub('"', "", fields)
      col <- which(fields %in% c("MAX_AF", "gnomAD_AF", "gnomADe_AF", "AF"))
      if (length(col)) {
        col <- col[1]
        csq <- inf$CSQ
        out <- vapply(seq_len(n), function(i) {
          x <- first_chr(csq, i)
          if (is.na(x)) return(NA_real_)
          parts <- strsplit(x, "\\|")[[1]]
          if (length(parts) < col) return(NA_real_)
          val <- suppressWarnings(as.numeric(parts[col]))
          if (is.na(val)) NA_real_ else val
        }, numeric(1))
      }
    }
  }
  out
}

#' Map SNPs to Target Bins
#'
#' Finds overlaps between extracted SNPs and valid genomic target bins, 
#' dropping off-target SNPs.
#'
#' @param snp_table A data.table of processed SNPs.
#' @param targets A data.table of target regions containing 'chromosome', 'start', 'end', 'bin', and 'is_target'.
#' @return A data.table of SNPs filtered and assigned to target bins.
#' @importFrom GenomicRanges makeGRangesFromDataFrame findOverlaps
#' @importFrom S4Vectors queryHits subjectHits
#' @importFrom data.table :=
#' @noRd
map_snps_to_bins <- function(snp_table, targets) {
  snp_gr <- makeGRangesFromDataFrame(
    snp_table,
    seqnames.field = "chromosome",
    start.field = "start",
    end.field = "end"
  )
  
  targets_gr <- makeGRangesFromDataFrame(
    targets,
    seqnames.field = "chromosome",
    start.field = "start",
    end.field = "end"
  )
  
  overlap <- findOverlaps(snp_gr, targets_gr)
  matched_indices <- subjectHits(overlap)
  snp_indices <- queryHits(overlap)
  
  # Map mapped bin IDs to SNPs
  snp_table[, bin := as.integer(NA)]
  snp_table[snp_indices, bin := targets$bin[matched_indices]]
  
  # Filter for SNPs falling within valid target bins
  valid_bins <- targets[is_target == TRUE]$bin
  snp_table <- snp_table[bin %in% valid_bins]
  
  return(snp_table)
}

#' Process SNPs from VCF
#'
#' Main wrapper: Loads and processes SNPs from a VCF file, calculates allele 
#' ratios, and maps the results to genomic target bins.
#'
#' @param vcf_file Path to the VCF file.
#' @param targets A data.table of target regions.
#' @param sample_name Optional sample name to match in VCF columns (the tumour).
#' @param normal_sample Optional name of the matched normal's column in the same VCF (the germline VCF with the
#'   tumour genotyped at its sites); when given, the normal's
#'   depths and genotype are carried along and the SNP evidence is in tumour-normal mode.
#' @param vcf_sample Optional exact name of the tumour's column. Without it the tumour column is the only column; or,
#'   with \code{normal_sample} and two columns, the other one; or the single column matched to \code{sample_name}.
#'   Otherwise, and when a named column is not in the VCF, processing stops.
#' @return A data.table containing processed SNP information, or NULL if the VCF cannot be read or processed.
#'   Attribute \code{vcf_sample} names the column used for the tumour.
#' @importFrom VariantAnnotation readVcf
#' @importFrom stringr str_detect
#' @noRd
process_snps <- function(vcf_file, targets, sample_name = NULL, normal_sample = NULL, vcf_sample = NULL) {
  if (is.null(vcf_file) || !file.exists(vcf_file)) {
    return(NULL)
  }
  
  # 1. Validation
  if (!grepl("\\.vcf(\\.b?gz)?$", vcf_file, ignore.case = TRUE)) {
    warning("SNP vcf file appears incorrect (extension check)")
    return(NULL)
  }
  
  message("Processing SNPs from VCF: ", vcf_file)

  # 2. Read
  vcf <- tryCatch(readVcf(vcf_file), error = function(e) {
    warning("Failed to read SNP VCF: ", conditionMessage(e))
    NULL
  })
  if (is.null(vcf)) return(NULL)

  # 3. The tumour column, and the normal column when named: a column that cannot be found stops the run
  cols <- colnames(vcf)
  if (!is.null(normal_sample) && sum(cols == normal_sample) != 1) {
    stop("normal_sample '", normal_sample, "' is not a column of the SNP VCF", call. = FALSE)
  }
  tumour_col <- if (!is.null(vcf_sample)) {
    if (sum(cols == vcf_sample) != 1) stop("vcf_sample '", vcf_sample, "' is not a column of the SNP VCF", call. = FALSE)
    vcf_sample
  } else if (length(cols) == 2 && !is.null(normal_sample)) {
    setdiff(cols, normal_sample)
  } else {
    colnames(match_vcf_sample(vcf, sample_name))
  }
  if (!is.null(normal_sample)) {
    if (tumour_col == normal_sample) stop("the tumour and normal columns of the SNP VCF are the same", call. = FALSE)
    vcf <- vcf[, c(tumour_col, normal_sample)]
  } else {
    vcf <- vcf[, tumour_col]
  }

  # 4. Extract and map, with error handling
  tryCatch({
    # Extract, filter, and format SNPs
    snp_table <- extract_snp_table(vcf)
    
    # Map to genomic target bins
    final_snp_table <- map_snps_to_bins(snp_table, targets)
    attr(final_snp_table, "vcf_sample") <- tumour_col

    return(final_snp_table)
  }, error = function(e) {
    warning("Failed to process SNP VCF: ", e$message)
    return(NULL)
  })
}