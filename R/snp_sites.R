# SNP site classes, the input mode of the SNP VCF, and the sex inferred from heterozygous sites. The classes feed the
# allelic pass of the segmentation (R/allelic.R) and the per-segment summaries for estimators outside Jumble.
#
# With a matched normal, the normal's genotype says which sites are heterozygous (Conpair's site definition). Without
# one, the tumor's own allele ratios say it: a site is homozygous only when it sits inside the homozygous band at 0
# and 1; everything else is heterozygous, symmetrically, so that the imbalanced heterozygous sites of
# a loss of heterozygosity stay heterozygous.

# Reads a site needs: of each allele where the tumor's own reads call it heterozygous (tumor-only input), in all
# where the genotype comes from the matched normal
SNP_MIN_READS <- 3L
# Tumor-only input: the homozygous clusters and the kind of input are read from sites at least this deep
SNP_BAND_MIN_DEPTH <- 20L
# Tumor-only input: sites within this distance of 0 or 1 define the homozygous clusters, and a VCF where at least
# this share of the deep sites lies there is taken as unfiltered (homozygous sites present); otherwise it was filtered
# to heterozygous sites upstream
SNP_HOM_EDGE <- 0.02
SNP_UNFILTERED_SHARE <- 0.05
# The homozygous band: three spreads of the sites at least SNP_BAND_MIN_DEPTH deep within this distance of 0 or 1,
# never narrower than SNP_HOM_EDGE nor wider than this
SNP_HOM_BAND_MAX <- 0.10
SNP_HOM_SPREAD_MIN_SITES <- 50L

#' Classify SNP sites
#'
#' Adds `site_class` (`het`, `hom_alt`, `other`) to a SNP table and records the mode as attribute `snp_mode`
#' (`tumour_normal`, `tumour_only`) and the kind of input as `snp_input`.
#'
#' **Tumor-normal** (`normal_AD`, `normal_RD` present, with depths or genotypes for the normal): the normal's genotype (`normal_GT`) decides; without a
#' genotype, the normal's allele ratio (0.2 to 0.8 heterozygous, 0.9 and above homozygous alternate, at depth 15).
#' The tumor needs `r SNP_MIN_READS` reads at the site. `snp_input` is `normal_genotyped`.
#'
#' **Tumor-only**: a site is `het` only with `r SNP_MIN_READS` or more reads of each allele. The sites at least
#' `r SNP_BAND_MIN_DEPTH` deep within `r SNP_HOM_EDGE` of 0 or 1 form the homozygous clusters. When they are at least
#' `r SNP_UNFILTERED_SHARE` of the sites that deep the VCF is `unfiltered`: a site with `r SNP_MIN_READS` reads is
#' `hom_alt` when its ratio is within the homozygous band of 1 and `other` when within it of 0, the band being three
#' spreads (`mad` about the edge) of the sites at least `r SNP_BAND_MIN_DEPTH` deep within `r SNP_HOM_BAND_MAX` of 0
#' or 1, between `r SNP_HOM_EDGE` and `r SNP_HOM_BAND_MAX`, and `r SNP_HOM_EDGE` when there are fewer than
#' `r SNP_HOM_SPREAD_MIN_SITES` such sites; a site between the bands is `het`.
#' Otherwise the VCF is `het_filtered` and every site with enough reads of each allele is `het`. A heterozygous site
#' under loss of heterozygosity at a tumor DNA fraction near one shows too few reads of the lost allele, or lands in
#' the band, and is lost; that is inherent to tumor-only input and is why the matched normal is preferred.
#'
#' Every other site is `other`.
#'
#' @param snp_table SNP table with `allele_ratio`, `DP`, `AD`, `RD`; optionally `normal_AD`, `normal_RD`,
#'   `normal_GT`.
#' @param mode `"auto"` (tumor-normal when the normal has depths or genotypes), `"tumour_only"` or `"tumour_normal"`.
#' @return The table with `site_class`; attributes `snp_mode`, `snp_input`, `hom_band` (the band applied, `NA` when
#'   none).
#' @noRd
classify_snp_sites <- function(snp_table, mode = c("auto", "tumour_only", "tumour_normal")) {
  mode <- match.arg(mode)
  s <- data.table::as.data.table(snp_table)
  normal_gt_usable <- "normal_GT" %in% names(s) &&
    any(gsub("|", "/", as.character(s$normal_GT), fixed = TRUE) %in% c("0/0", "0/1", "1/0", "1/1"))
  has_normal <- all(c("normal_AD", "normal_RD") %in% names(s)) && (any(!is.na(s$normal_AD)) || normal_gt_usable)
  if (mode == "auto") mode <- if (has_normal) "tumour_normal" else "tumour_only"
  if (mode == "tumour_normal" && !has_normal) stop('mode "tumour_normal" needs normal_AD and normal_RD', call. = FALSE)
  s[, site_class := "other"]
  read <- !is.na(s$DP) & s$DP >= SNP_MIN_READS
  deep <- !is.na(s$DP) & s$DP >= SNP_BAND_MIN_DEPTH
  hom_band <- NA_real_
  if (mode == "tumour_normal") {
    input <- "normal_genotyped"
    gt <- if ("normal_GT" %in% names(s)) gsub("|", "/", as.character(s$normal_GT), fixed = TRUE) else rep(NA_character_, nrow(s))
    n_dp <- s$normal_AD + s$normal_RD
    n_ratio <- s$normal_AD / n_dp
    het_gt <- !is.na(gt) & gt %in% c("0/1", "1/0")
    hom_gt <- !is.na(gt) & gt == "1/1"
    use_ratio <- is.na(gt) | gt %in% c("./.", ".", "", "NA")
    by_ratio_het <- use_ratio & !is.na(n_dp) & n_dp >= 15 & n_ratio >= 0.2 & n_ratio <= 0.8
    by_ratio_hom <- use_ratio & !is.na(n_dp) & n_dp >= 15 & n_ratio >= 0.9
    s[read & (het_gt | by_ratio_het), site_class := "het"]
    s[read & (hom_gt | by_ratio_hom), site_class := "hom_alt"]
  } else {
    r <- s$allele_ratio
    both <- read & !is.na(s$AD) & !is.na(s$RD) & s$AD >= SNP_MIN_READS & s$RD >= SNP_MIN_READS
    at_edge <- deep & !is.na(r) & (r <= SNP_HOM_EDGE | r >= 1 - SNP_HOM_EDGE)
    input <- if (sum(deep) > 0 && mean(at_edge[deep]) >= SNP_UNFILTERED_SHARE) "unfiltered" else "het_filtered"
    if (input == "unfiltered") {
      edge <- pmin(r, 1 - r)                                 # distance to the nearer of 0 and 1
      cluster <- edge[deep & !is.na(edge) & edge <= SNP_HOM_BAND_MAX]
      spread <- if (length(cluster) >= SNP_HOM_SPREAD_MIN_SITES) stats::mad(cluster, center = 0) else 0
      hom_band <- min(SNP_HOM_BAND_MAX, max(SNP_HOM_EDGE, 3 * spread))
      s[both & !is.na(r) & r > hom_band & r < 1 - hom_band, site_class := "het"]
      s[read & !is.na(r) & r >= 1 - hom_band, site_class := "hom_alt"]
    } else {
      s[both & !is.na(r), site_class := "het"]
    }
  }
  data.table::setattr(s, "snp_mode", mode)
  data.table::setattr(s, "snp_input", input)
  data.table::setattr(s, "hom_band", hom_band)
  s[]
}

#' Mode and input kind of a classified SNP table
#' @noRd
snp_mode_of <- function(snp_table) {
  m <- attr(snp_table, "snp_mode")
  if (is.null(m)) NA_character_ else m
}
snp_input_of <- function(snp_table) {
  m <- attr(snp_table, "snp_input")
  if (is.null(m)) NA_character_ else m
}

#' Sex from the density of heterozygous sites on X
#'
#' Heterozygous sites per target bin on the non-pseudoautosomal X, relative to the autosomes: below 0.01 male, above
#' 0.05 female, between them `NA`. Needs at least 100 non-pseudoautosomal X target bins. The pseudoautosomal
#' regions are taken as the spans that cover both the hg19 and the hg38 definitions.
#'
#' @param is_het Logical, one value per row of `snp_table`: the site is heterozygous.
#' @param snp_table SNP table with `chromosome` and `start`.
#' @param targets Targets with `chromosome`, `start`, `end`, `is_target`.
#' @return `"male"`, `"female"` or `NA_character_`.
#' @noRd
infer_sex_from_het <- function(is_het, snp_table, targets) {
  is_het[is.na(is_het)] <- FALSE
  chrom_clean <- stringr::str_remove(as.character(targets$chromosome), "^chr")
  # PAR1 hg19 chrX:60001-2699520, hg38 chrX:10001-2781479; PAR2 hg19 chrX:154931044-155260560, hg38 chrX:155701383-156030895
  par_start <- c(10001, 154931044)
  par_end   <- c(2781479, 156030895)
  is_x_target <- chrom_clean == "X" & targets$is_target == TRUE
  is_par_target <- is_x_target &
    ((targets$start >= par_start[1] & targets$end <= par_end[1]) |
     (targets$start >= par_start[2] & targets$end <= par_end[2]))
  n_x_targets <- sum(is_x_target & !is_par_target)
  if (n_x_targets < 100) return(NA_character_)
  snp_chrom <- stringr::str_remove(as.character(snp_table$chromosome), "^chr")
  autosomes <- as.character(1:22)
  is_par_snp <- snp_chrom == "X" &
    ((snp_table$start >= par_start[1] & snp_table$start <= par_end[1]) |
     (snp_table$start >= par_start[2] & snp_table$start <= par_end[2]))
  het_x    <- sum(is_het & snp_chrom == "X" & !is_par_snp)
  het_auto <- sum(is_het & snp_chrom %in% autosomes)
  n_auto_targets <- sum(chrom_clean %in% autosomes & targets$is_target == TRUE)
  if (n_auto_targets == 0 || het_auto == 0) return(NA_character_)
  ratio <- (het_x / n_x_targets) / (het_auto / n_auto_targets)
  if (ratio < 0.01) "male" else if (ratio > 0.05) "female" else NA_character_
}
