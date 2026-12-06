# Which reference components are fitted (see select_reference_components()): a component must carry at least this
# share of the components' variance, and at most this many are kept.
REF_COMPONENT_MIN_SHARE <- 0.0005
REF_COMPONENT_MAX <- 25L

#' Reconstruct Targets from Reference Counts
#'
#' Rebuilds target data.table from reference allcounts and template
#'
#' @param reference Reference object with allcounts and target_template
#' @param exclude_long_fragments If TRUE, use count_medium (<=300bp) instead of
#'   count (fragments up to 1,000 bp) as the main depth signal.
#' @return data.table with reconstructed targets from all reference samples
#' @noRd
reconstruct_targets_from_reference <- function(reference, exclude_long_fragments = FALSE) {
  allcounts <- reference$allcounts
  target_template <- reference$target_template
  
  targetlist <- list()
  for (i in seq_along(allcounts)) {
    counts <- allcounts[[i]]
    t <- data.table::copy(target_template)
    t[, sample := paste0("ref_", i)]
    
    if (exclude_long_fragments && !is.null(counts$count_medium)) {
      t[, count := counts$count_medium]
    } else {
      t[, count := counts$count]
    }
    t[, count_short := counts$count_short]
    
    targetlist[[i]] <- t
  }
  
  if (length(targetlist) == 0) return(data.table::data.table())
  data.table::rbindlist(targetlist)
}

#' Apply Value Floor
#'
#' Helper to replace values below 1 with 1 (for log safety)
#'
#' @param x Numeric vector
#' @return Vector with floor of 1 and NA replaced
#' @noRd
apply_value_floor <- function(x) {
  x[x < 1] <- 1
  x[is.na(x)] <- 1
  x
}

#' Filter Bins by Coverage Thresholds
#'
#' Remove bins with extremely low or high coverage
#'
#' @param targets data.table with count column
#' @return Filtered targets
#' @noRd
filter_bins_by_coverage <- function(targets) {
  if (!"count" %in% names(targets)) return(targets)
  if (!"is_target" %in% names(targets)) return(targets)
  if (sum(targets$is_target == TRUE) == 0) return(targets)

  keep_bins <- integer()

  for (is_target_value in c(TRUE, FALSE)) {
    subset <- targets[is_target == is_target_value]
    if (nrow(subset) == 0) next

    bin_medians <- subset[, .(m = median(count, na.rm = TRUE)), by = bin]
    group_median <- median(bin_medians$m, na.rm = TRUE)
    if (!is.finite(group_median)) next
    if (group_median <= 0) {
      message(sprintf("Coverage filter: the median count of the %s bins is zero; none of them is used.",
                      if (is_target_value) "target" else "background"))
      next
    }

    # Low coverage threshold (10% of within-group median - removes noisy bins)
    threshold_low <- group_median * 0.10
    if (is.finite(threshold_low)) {
      bin_medians <- bin_medians[m > threshold_low]
    }

    # High coverage threshold (20x within-group median)
    threshold_high <- group_median / 0.05
    if (is.finite(threshold_high)) {
      bin_medians <- bin_medians[m < threshold_high]
    }

    keep_group_bins <- bin_medians$bin

    # Variance filter: remove bins with SD > 3x median SD across reference samples
    # (only applicable when multiple samples are present, i.e. during reference PCA)
    if ("sample" %in% names(subset)) {
      sub <- subset[bin %in% keep_group_bins]
      sub[, chrom_group := sub("^chr", "", as.character(chromosome))]
      sub[!chrom_group %in% c("X", "Y"), chrom_group := "auto"]
      bin_sd <- sub[, .(sd_count = sd(count, na.rm = TRUE)), by = .(bin, chrom_group)]
      median_sd <- median(bin_sd$sd_count, na.rm = TRUE)
      keep_group_bins <- bin_sd[chrom_group == "auto"]$bin
      if (is.finite(median_sd) && median_sd > 0) {
        keep_group_bins <- bin_sd[chrom_group == "auto" & sd_count <= 3 * median_sd]$bin
      }
      # Sex chromosomes: samples with one and with two X chromosomes differ about twofold on X, which the raw spread
      # would read as noise, dropping most X bins. Counts are taken relative to each sample's own median on that chromosome
      # and compared with that chromosome's own median spread.
      for (cg in c("X", "Y")) {
        s <- sub[chrom_group == cg]
        if (!nrow(s)) next
        s[, rel := count / max(stats::median(count, na.rm = TRUE), 1), by = sample]
        rel_sd <- s[, .(sd_rel = sd(rel, na.rm = TRUE)), by = bin]
        msd <- median(rel_sd$sd_rel, na.rm = TRUE)
        keep_group_bins <- c(keep_group_bins, if (is.finite(msd) && msd > 0) rel_sd[sd_rel <= 3 * msd]$bin else rel_sd$bin)
      }
    }

    keep_bins <- c(keep_bins, keep_group_bins)
  }

  targets[bin %in% keep_bins]
}

#' Log2 of Counts
#'
#' log2 of the counts after the value floor
#'
#' @param targets data.table with count column
#' @param count_col Column name to convert
#' @param output_col Name for output column
#' @return Modified targets with output_col added
#' @noRd
calculate_logr <- function(targets, count_col, output_col) {
  targets[[output_col]] <- log2(apply_value_floor(targets[[count_col]]))
  targets
}

weighted_median <- function(x, w) {
  valid <- is.finite(x) & is.finite(w) & w > 0
  if (sum(valid) == 0) return(NA_real_)
  x <- x[valid]
  w <- w[valid]
  o <- order(x)
  x <- x[o]
  w <- w[o]
  p <- cumsum(w) / sum(w)
  x[which(p >= 0.5)[1]]
}

#' Median Correct by Backbone
#'
#' Subtract weighted median of backbone bins from each sample/target group
#'
#' @param targets data.table with backbone_weight and is_target columns
#' @param lr_col Column name with log ratio values
#' @return Modified targets
#' @noRd
median_correct_backbone <- function(targets, lr_col) {
  # Ensure we have a proper copy (avoids data.table shallow copy warning)
  targets <- data.table::copy(targets)
  
  targets[, (lr_col) := get(lr_col) - weighted_median(get(lr_col), backbone_weight),
    by = c("sample", "is_target")
  ]
  targets
}

#' Detect Sample Sex
#'
#' Infer sample sex from X chromosome median (for X correction)
#' and Y chromosome median (for Y correction), independently.
#' The X-based and Y-based assignments are used for their respective chromosome corrections.
#'
#' @param targets data.table
#' @param lr_col Column name with log ratio values
#' @return data.table with male_from_x, male_from_y columns
#' @noRd
detect_sample_sex <- function(targets, lr_col) {
  # Ensure we have a proper copy (avoids data.table shallow copy warning)
  targets <- data.table::copy(targets)
  
  # X chromosome median (untiled bins only)
  targets[, xmedian := median(get(lr_col)[chromosome == "X" & is_tiled == FALSE],
    na.rm = TRUE
  ), by = "sample"]
  targets[, male_from_x := 2^xmedian < 0.75]
  
  # Y chromosome median
  targets[, ymedian := median(get(lr_col)[chromosome == "Y"], na.rm = TRUE),
    by = "sample"
  ]
  targets[, male_from_y := 2^ymedian > 0.25]
  
  targets
}

#' Apply Sex Chromosome Corrections
#'
#' Adjust X chromosome using X-based sex detection and
#' Y chromosome using Y-based sex detection, independently.
#'
#' @param targets data.table with male_from_x and male_from_y columns
#' @param lr_col Column name with log ratio values
#' @param genome Genome build (\code{"hg19"} or \code{"hg38"}); boundaries from \code{\link{sex_chromosome_bounds}}.
#' @return Modified targets with sex-chromosome-corrected values
#' @noRd
correct_sex_chromosomes <- function(targets, lr_col, genome = "hg19") {
  # Ensure we have a proper copy (avoids data.table shallow copy warning)
  targets <- data.table::copy(targets)
  b <- sex_chromosome_bounds(genome)

  # chrX bins outside both pseudoautosomal regions
  targets[, nonPA := chromosome %in% c("X") & start > b[["par1_end"]] & end < b[["par2_start"]]]
  
  # X chromosome correction for males (using X-based sex)
  if (any(targets$male_from_x == TRUE, na.rm = TRUE)) {
    targets[chromosome == "X" & male_from_x == TRUE & nonPA, 
            (lr_col) := get(lr_col) + 1]
  }
  
  # Y chromosome correction for males (using Y-based sex)
  if (any(targets$male_from_y == TRUE, na.rm = TRUE)) {
    targets[male_from_y == TRUE & chromosome == "Y" & end < b[["yq12_start"]],
            (lr_col) := get(lr_col) + 1]
  }
  
  # Y values to NA for females (using Y-based sex)
  targets[chromosome == "Y" & male_from_y == FALSE, (lr_col) := NA]
  
  targets
}

#' Sex-Chromosome Boundaries by Genome Build
#'
#' The end of the first and the start of the second pseudoautosomal region on chrX (Genome Reference Consortium:
#' GRCh37 PAR1 chrX:60,001-2,699,520 and PAR2 154,931,044-155,260,560; GRCh38 PAR1 10,001-2,781,479 and PAR2
#' 155,701,383-156,030,895) and the start of the chrY heterochromatin, band Yq12 in the UCSC cytoBand tables bundled
#' in \code{inst/extdata} (hg19 28,800,000; hg38 26,600,000).
#'
#' @param genome \code{"hg19"} or \code{"hg38"}; \code{NULL} is taken as \code{"hg19"}, the package default.
#' @return Named numeric vector: \code{par1_end}, \code{par2_start}, \code{yq12_start}.
#' @noRd
sex_chromosome_bounds <- function(genome = "hg19") {
  tab <- list(hg19 = c(par1_end = 2699520, par2_start = 154931044, yq12_start = 28800000),
              hg38 = c(par1_end = 2781479, par2_start = 155701383, yq12_start = 26600000))
  if (is.null(genome)) genome <- "hg19"
  if (!genome %in% names(tab)) stop("sex_chromosome_bounds: unsupported genome '", genome, "' (hg19 or hg38)")
  tab[[genome]]
}

#' Clean Temporary Sex Detection Columns
#'
#' @param targets data.table
#' @return Modified targets with temp columns removed
#' @noRd
cleanup_sex_columns <- function(targets) {
  # Ensure we have a proper copy (avoids data.table shallow copy warning)
  targets <- data.table::copy(targets)
  cols_to_remove <- intersect(
    c("xmedian", "ymedian", "male_from_x", "male_from_y", "male", "nonPA"),
    names(targets)
  )
  if (length(cols_to_remove) > 0) targets[, (cols_to_remove) := NULL]
  targets
}

#' Impute Missing Values
#'
#' Replace a missing log ratio by 0, the backbone-centered neutral value, so that the output does not depend on the
#' random-number state.
#'
#' @param targets data.table
#' @param lr_col Column name with log ratios
#' @return Modified targets with imputed values
#' @noRd
impute_missing_logr <- function(targets, lr_col) {
  # Ensure we have a proper copy (avoids data.table shallow copy warning)
  targets <- data.table::copy(targets)
  targets[is.na(get(lr_col)), (lr_col) := 0]
  targets
}

#' Apply Bin Median Correction
#'
#' Subtract bin-wise median (reference correction)
#'
#' @param targets data.table
#' @param lr_col Column name with log ratios
#' @param ref_col Name for output reference median column
#' @return Modified targets with reference-corrected values
#' @noRd
apply_bin_median_correction <- function(targets, lr_col, ref_col) {
  # Ensure we have a proper copy (avoids data.table shallow copy warning)
  targets <- data.table::copy(targets)
  targets[, (ref_col) := median(get(lr_col), na.rm = TRUE), by = bin]
  targets[, (lr_col) := get(lr_col) - get(ref_col)]
  targets
}

#' Cast Matrix for PCA
#'
#' Convert long-format data to wide matrix for PCA
#'
#' @param targets data.table with bin, sample, and value columns
#' @param formula_cols Formula for dcast (e.g., "bin ~ sample")
#' @param value_col Column to spread
#' @return data.table in wide format with 'bin' and sample columns
#' @noRd
cast_to_matrix <- function(targets, formula_cols, value_col) {
  data.table::dcast(targets[, c("bin", "sample", value_col), with = FALSE],
                    formula = formula_cols,
                    value.var = value_col)
}

#' Perform PCA on Subset
#'
#' Helper to perform PCA on specific bins (targets or background)
#'
#' @param matrix data.table with bin column and sample columns (wide format)
#' @param bin_list Vector of bins to include in PCA
#' @return data.table with PCA scores (PC1, PC2, ...) and bin column, or NULL
#' @noRd
perform_pca_on_bins <- function(matrix, bin_list) {
  if (length(bin_list) == 0) return(NULL)
  
  submatrix <- matrix[bin %in% bin_list, -1, with = FALSE]
  if (ncol(submatrix) < 2) return(NULL)  # Need at least 2 samples
  
  pca_result <- stats::prcomp(submatrix, center = FALSE, scale. = FALSE)
  dt <- as.data.table(pca_result$x)
  dt$bin <- matrix[bin %in% bin_list]$bin
  
  dt
}

#' Prepare Bin Metadata for Correction
#'
#' Extract reference median values for later normalization
#'
#' @param targets data.table with refmedian columns
#' @return data.table with unique bin-level metadata
#' @noRd
prepare_bin_metadata <- function(targets) {
  if (!"refmedian_short" %in% names(targets)) targets <- data.table::copy(targets)[, refmedian_short := NA_real_]
  unique(targets[, .(bin, refmedian, refmedian_short)])
}

#' Filter Valid Bins
#'
#' Identify bins that survived QC filtering
#'
#' @param matrix data.table with bin column
#' @return Vector of valid bins
#' @noRd
extract_valid_bins <- function(matrix) {
  matrix$bin
}

#' Extract Bin Subset for PCA
#'
#' Get bins of specific type (target or background)
#'
#' @param target_template data.table with bin column
#' @param is_target_bool Logical: TRUE for targets, FALSE for background
#' @param valid_bins Bins that passed QC
#' @return Vector of bins of specified type
#' @noRd
get_bins_by_type <- function(target_template, is_target_bool, valid_bins = NULL) {
  bins <- target_template[is_target == is_target_bool]$bin
  if (!is.null(valid_bins)) {
    bins <- bins[bins %in% valid_bins]
  }
  bins
}

#' Basis of the Joint Reference Fit
#'
#' The columns one robust fit removes from a sample's log ratio: a constant, the reference median of each bin (fitted,
#' not subtracted), a natural cubic spline of GC content (4 degrees of freedom, columns standardized) and the
#' reference components. GC is therefore never corrected after the reference: profile, GC and components are
#' estimated together (\code{docs/METHODS.md} section 4.5).
#'
#' @param data data.table with \code{gc}, the reference median column and \code{PC1}, \code{PC2}, ... columns.
#' @param ref_col Name of the reference median column.
#' @param gc_df Degrees of freedom of the GC spline.
#' @return A numeric matrix, one row per row of \code{data}.
#' @importFrom splines ns
#' @noRd
joint_basis <- function(data, ref_col = "refmedian", gc_df = 4L) {
  n <- nrow(data)
  m <- if (ref_col %in% names(data)) data[[ref_col]] else rep(0, n)
  m[!is.finite(m)] <- 0
  cols <- list(intercept = rep(1, n), refmedian = m)
  g <- data$gc
  if (!is.null(g) && sum(is.finite(g)) >= 20 && length(unique(g[is.finite(g)])) >= 5) {
    g[!is.finite(g)] <- stats::median(g[is.finite(g)])
    B <- splines::ns(g, df = gc_df)
    for (k in seq_len(ncol(B))) {
      s <- stats::sd(B[, k])
      cols[[paste0("gc", k)]] <- if (is.finite(s) && s > 0) (B[, k] - mean(B[, k])) / s else B[, k] * 0
    }
  }
  pcs <- grep("^PC[0-9]+$", names(data), value = TRUE)
  pcs <- pcs[order(as.integer(sub("^PC", "", pcs)))]
  for (p in pcs) cols[[p]] <- data[[p]]
  do.call(cbind, cols)
}

#' Reference Components Worth Fitting
#'
#' The reference components (4.4) are one per reference sample, ordered by the variance they explain. On a large
#' reference most of them are noise: the components past the leading ones each carry very little of the variance
#' and decay smoothly, the signature of a random-matrix bulk rather than of structure. Fitting them is expensive (the solver's cost grows with the square of the basis width, over up to 200
#' iterations) and gives the fit more directions in which to absorb a real copy-number change.
#'
#' Kept are the leading components that each explain at least \code{min_share} of the components' variance, at most
#' \code{max_components} of them, and at least the first unless none carries variance. On a reference of 25 samples or fewer the ceiling drops no component. The ceiling is
#' what decides the background decomposition, whose spectrum is nearly flat (its bins are fewer and noisier), so a
#' variance floor alone would keep everything there.
#'
#' @param X Basis matrix from \code{\link{joint_basis}}.
#' @param min_share Smallest share of the components' variance a component may carry (default 0.0005).
#' @param max_components Most components kept (default 25).
#' @return \code{X} with the dropped component columns removed.
#' @noRd
select_reference_components <- function(X, min_share = REF_COMPONENT_MIN_SHARE,
                                        max_components = REF_COMPONENT_MAX) {
  pcs <- grep("^PC[0-9]+$", colnames(X))
  if (length(pcs) <= 1) return(X)
  v <- apply(X[, pcs, drop = FALSE], 2, function(col) stats::var(col, na.rm = TRUE))
  v[!is.finite(v)] <- 0
  if (sum(v) <= 0) return(X[, -pcs, drop = FALSE])   # no component carries variance: none is kept
  share <- v / sum(v)
  # the components come ordered by variance, so what is kept is a leading block
  k <- min(max_components, max(1L, sum(share >= min_share)))
  if (k >= length(pcs)) return(X)
  X[, -pcs[-seq_len(k)], drop = FALSE]
}

#' Linearly Independent Basis Columns
#'
#' Indices of a maximal set of linearly independent columns (pivoted QR), so that a basis made collinear by a small
#' reference (few samples, few components) is fitted on its independent part rather than failing.
#'
#' @param X Numeric matrix.
#' @return Integer column indices, in their original order.
#' @noRd
independent_columns <- function(X) {
  norms <- sqrt(colSums(X^2))
  keep <- which(is.finite(norms) & norms > 1e-9 * max(norms[is.finite(norms)]))
  if (!length(keep)) return(integer(0))
  q <- qr(sweep(X[, keep, drop = FALSE], 2, norms[keep], "/"), tol = 1e-7)
  keep[sort(q$pivot[seq_len(q$rank)])]
}

#' L1 + Total-Variation Fit
#'
#' Minimizes \eqn{\sum_i w_i |y_i - (Xc)_i| + \lambda \sum_i \min(w_i, w_{i+1}) |\Delta(y - Xc)_i|} over all
#' coefficients at once by iteratively reweighted least squares (weights \eqn{1/\max(|r|, \epsilon)} on the
#' residuals and on their first differences, times the bin weights), started from weighted least squares.
#' Deterministic. The bin weights are the backbone
#' weights (\code{\link{compute_backbone_weights}}): a gene of more than 25 bins weighs as 25 bins in all, so a large
#' gene that is lost cannot steer the fit (the GC term above all) towards its own level; bins of weight 0 (chrX and
#' chrY) are not fitted but are corrected by the fit.
#'
#' @param y Numeric vector (log ratios, in genomic order).
#' @param X Basis matrix from \code{\link{joint_basis}}.
#' @param w Bin weights (\code{NULL}: all 1).
#' @param lambda Total-variation weight (default 1).
#' @param max_iter Maximum iterations.
#' @param tol Relative change of the objective at which iteration stops.
#' @param eps Smallest absolute residual used in the weights.
#' @param min_share,max_components Which reference components are fitted
#'   (\code{\link{select_reference_components}}).
#' @return The fitted values \eqn{Xc} (\code{NA} where a basis column is missing), with the attribute
#'   \code{n_components}: the reference components the fit used, 0 when no fit is made.
#' @noRd
fit_l1_tv <- function(y, X, w = NULL, lambda = 1.0, max_iter = 200L, tol = 1e-9, eps = 1e-4,
                      min_share = REF_COMPONENT_MIN_SHARE, max_components = REF_COMPONENT_MAX) {
  if (is.null(w)) w <- rep(1, length(y))
  X <- select_reference_components(X, min_share, max_components)
  keep <- is.finite(y) & stats::complete.cases(X) & is.finite(w) & w > 0
  # the fit is made on the linearly independent columns: its size is checked and its components counted on them
  X <- X[, independent_columns(X[keep, , drop = FALSE]), drop = FALSE]
  if (sum(keep) < ncol(X) + 5) return(with_components(rep(0, length(y)), 0L))
  n_comp <- length(grep("^PC[0-9]+$", colnames(X)))
  y0 <- y[keep]; X0 <- X[keep, , drop = FALSE]; w0 <- w[keep]
  DX <- diff(X0); Dy <- diff(y0); v0 <- pmin(w0[-1], w0[-length(w0)])
  solve_weighted <- function(w, v) {
    # weighted least squares on the stacked system (residuals and their differences), by QR: no normal equations
    Z <- rbind(X0 * sqrt(w), DX * sqrt(v))
    z <- c(y0 * sqrt(w), Dy * sqrt(v))
    cf <- qr.coef(qr(Z), z)
    cf[is.na(cf)] <- 0
    as.numeric(cf)
  }
  coef <- solve_weighted(w0, lambda * v0)
  objective <- function(cf) sum(w0 * abs(y0 - X0 %*% cf)) + lambda * sum(v0 * abs(Dy - DX %*% cf))
  obj <- objective(coef)
  for (it in seq_len(max_iter)) {
    r <- as.numeric(y0 - X0 %*% coef); dr <- as.numeric(Dy - DX %*% coef)
    cand <- solve_weighted(w0 / pmax(abs(r), eps), lambda * v0 / pmax(abs(dr), eps))
    obj_new <- objective(cand)
    if (!is.finite(obj_new) || obj_new > obj) break
    done <- (obj - obj_new) <= tol * max(1, obj)
    coef <- cand; obj <- obj_new
    if (done) break
  }
  out <- rep(NA_real_, length(y))
  ok <- stats::complete.cases(X)
  out[ok] <- as.numeric(X[ok, , drop = FALSE] %*% coef)
  with_components(out, n_comp)
}

#' Tag a fitted vector with the number of reference components the fit used (read by the quality table)
#' @return `x` with the attribute `n_components` set.
#' @noRd
with_components <- function(x, n) { attr(x, "n_components") <- as.integer(n); x }

#' Robust Regression Fit of the Joint Basis
#'
#' Huber M-estimation (\code{R/robust_lm.R}) of the log ratio on the basis of \code{\link{joint_basis}}, trained on
#' the backbone bins (thinned deterministically to 20000), with the reference components of
#' \code{\link{select_reference_components}} and the backbone weights as case weights.
#'
#' @param y Numeric vector of log ratios.
#' @param X Basis matrix from \code{\link{joint_basis}}.
#' @param train_indices Logical training mask, or NULL for all rows.
#' @param w Bin weights (\code{NULL}: all 1).
#' @param min_share,max_components Which reference components are fitted
#'   (\code{\link{select_reference_components}}).
#' @return The fitted values.
#' @noRd
fit_robust_joint <- function(y, X, train_indices = NULL, w = NULL,
                             min_share = REF_COMPONENT_MIN_SHARE, max_components = REF_COMPONENT_MAX) {
  X <- select_reference_components(X, min_share, max_components)
  train <- if (is.null(train_indices)) rep(TRUE, length(y)) else as.logical(train_indices)
  if (is.null(w)) w <- rep(1, length(y))
  train <- which(train & is.finite(y) & stats::complete.cases(X) & is.finite(w) & w > 0)
  if (length(train) > 20000) train <- train[round(seq(1, length(train), length.out = 20000))]
  X <- X[, independent_columns(X[train, , drop = FALSE]), drop = FALSE]
  if (length(train) < ncol(X) + 5) return(with_components(rep(0, length(y)), 0L))
  n_comp <- length(grep("^PC[0-9]+$", colnames(X)))
  fit <- tryCatch(robust_lm_fit(X[train, , drop = FALSE], y[train], weights = w[train]), error = function(e) NULL)
  if (is.null(fit)) return(with_components(rep(0, length(y)), 0L))
  cf <- fit$coefficients; cf[is.na(cf)] <- 0
  out <- rep(NA_real_, length(y)); ok <- stats::complete.cases(X)
  out[ok] <- as.numeric(X[ok, , drop = FALSE] %*% cf)
  with_components(out, n_comp)
}

#' Apply the Joint Reference Fit
#'
#' Fits the sample's log ratio on the joint basis (constant, reference median, GC spline, reference components) in
#' one robust fit and returns the residual. Nothing is subtracted before this fit except the sample's own backbone
#' median, a single constant.
#'
#' @param data data.table with \code{lr}, \code{gc}, the reference median column and PC columns.
#' @param train_indices Logical training mask (backbone bins; used by the robust-regression path).
#' @param correction \code{"optim"} (L1 + total variation, default) or \code{"rlm"} (Huber regression).
#' @param ref_col Name of the reference median column.
#' @return Corrected log ratio vector.
#' @noRd
apply_combined_corrections <- function(data, train_indices = NULL, correction = "optim", ref_col = "refmedian") {
  X <- joint_basis(data, ref_col)
  w <- if ("backbone_weight" %in% names(data)) data$backbone_weight else NULL
  fitted <- if (correction == "optim") fit_l1_tv(data$lr, X, w) else fit_robust_joint(data$lr, X, train_indices, w)
  fitted[!is.finite(fitted)] <- 0
  with_components(data$lr - fitted, attr(fitted, "n_components"))
}

#' Apply Correction for Subset
#'
#' Applies the joint reference fit to the target or the background bins of a sample.
#'
#' @param targets data.table with all required columns
#' @param pca_data PCA results data.table
#' @param lr_col Column name with log ratios
#' @param output_col Column name for corrected output
#' @param is_target_bool Logical: TRUE for targets, FALSE for background
#' @param correction String indicating the method: "optim" (L1+TV) or "rlm" (Robust LM)
#' @return Modified targets with output_col updated
#' @noRd
apply_normalization_corrections <- function(targets, pca_data,
                                           lr_col, output_col,
                                           is_target_bool,
                                           correction = "optim") {
  if (is.null(pca_data)) {
    return(targets)
  }

  # Filter to subset (targets or background)
  ix <- targets$is_target == is_target_bool
  if (!any(ix)) return(targets)

  # Merge with PCA metadata (in bin order, which is genomic order)
  data <- merge(targets[ix], pca_data, by = "bin", all.x = TRUE)
  data[, lr := get(lr_col)]

  # Training mask (backbone) for the robust-regression path
  train_mask <- if ("backbone_weight" %in% names(data)) data$backbone_weight > 0 else NULL

  ref_col <- if (grepl("_short$", lr_col)) "refmedian_short" else "refmedian"
  corrected <- apply_combined_corrections(data, train_mask, correction, ref_col = ref_col)

  # Assign back
  data[, corrected_lr := as.numeric(corrected)]
  targets[data, (output_col) := i.corrected_lr, on = "bin"]
  # the quality table reports how many reference components the target fit of the main track used
  if (isTRUE(is_target_bool) && lr_col == "rawLR") data.table::setattr(targets, "fitted_components", attr(corrected, "n_components"))

  targets
}

#' Clamp Log Ratio Values
#'
#' Set min/max bounds on log ratios
#'
#' @param targets data.table
#' @param lr_col Column to clamp
#' @param min_val Minimum value
#' @param max_val Maximum value
#' @return Modified targets
#' @noRd
clamp_logr_values <- function(targets, lr_col, min_val, max_val) {
  # Ensure we have a proper copy (avoids data.table shallow copy warning)
  targets <- data.table::copy(targets)
  targets[get(lr_col) < min_val, (lr_col) := min_val]
  targets[get(lr_col) > max_val, (lr_col) := max_val]
  targets
}

#' Sort Targets Genomically
#'
#' Order by chromosome and genomic position
#'
#' @param targets data.table with chromosome and start columns
#' @return Sorted targets
#' @noRd
sort_genomically <- function(targets) {
  # Ensure we have a proper copy (avoids data.table shallow copy warning)
  targets <- data.table::copy(targets)
  
  chrom_levels <- c(as.character(1:22), "X", "Y")
  
  # Standardize chromosome names
  targets[, sort_chr := as.character(chromosome)]
  targets[, sort_chr := stringr::str_remove(sort_chr, "^chr")]
  targets[, sort_fac := factor(sort_chr, levels = chrom_levels)]
  
  # Sort by chromosome factor, then start position
  data.table::setorder(targets, sort_fac, start, na.last = TRUE)
  
  # Clean temp columns
  targets[, c("sort_chr", "sort_fac") := NULL]
  
  targets
}

#' Clean Up Temporary Columns
#'
#' Remove intermediate columns used during normalization
#'
#' @param targets data.table
#' @param cols_to_remove Character vector of column names
#' @return Modified targets
#' @noRd
cleanup_temp_columns <- function(targets, cols_to_remove) {
  # Ensure we have a proper copy (avoids data.table shallow copy warning)
  targets <- data.table::copy(targets)
  
  cols_exist <- cols_to_remove[cols_to_remove %in% names(targets)]
  if (length(cols_exist) > 0) {
    targets[, (cols_exist) := NULL]
  }
  targets
}

#' Compute Reference PCA
#'
#' Performs PCA on reference dataset to identify latent features for normalization.
#'
#' @param reference The reference object.
#' @param exclude_long_fragments If TRUE, use count_medium (<=300bp) instead of
#'   count (fragments up to 1,000 bp) as the main depth signal.
#' @return A list containing PCA results for targets and background.
#' @importFrom stats prcomp sd
#' @importFrom data.table dcast as.data.table setorder
#' @noRd
compute_reference_pca <- function(reference, exclude_long_fragments = FALSE, short_fragment_track = FALSE) {
  # 1. Reconstruct and define backbone
  targets <- reconstruct_targets_from_reference(reference, exclude_long_fragments = exclude_long_fragments)
  if ("chromosome" %in% names(targets)) {
    targets[, chromosome := clean_chrom_names(chromosome)]
  }
  targets <- define_backbone(targets)

  # 2. Filter bins by coverage
  targets <- filter_bins_by_coverage(targets)

  # 3. Calculate log ratios
  # The short-fragment track is a research option (docs/METHODS.md 2.2); off by default, only the main track is built.
  tracks <- if (isTRUE(short_fragment_track)) c("rawLR", "rawLR_short") else "rawLR"
  targets <- calculate_logr(targets, "count", "rawLR")
  if (isTRUE(short_fragment_track)) targets <- calculate_logr(targets, "count_short", "rawLR_short")

  # 4. Median correct to backbone
  for (tr in tracks) targets <- median_correct_backbone(targets, tr)

  # 5. Apply sex chromosome corrections
  for (tr in tracks) {
    targets <- detect_sample_sex(targets, tr)
    targets <- correct_sex_chromosomes(targets, tr, genome = reference$genome)
  }
  targets <- cleanup_sex_columns(targets)

  # 6. Impute and median correct
  for (tr in tracks) targets <- impute_missing_logr(targets, tr)
  targets <- apply_bin_median_correction(targets, "rawLR", "refmedian")
  if (isTRUE(short_fragment_track)) {
    targets <- apply_bin_median_correction(targets, "rawLR_short", "refmedian_short")
  } else {
    targets <- data.table::copy(targets)[, refmedian_short := NA_real_]
  }

  # 7. Cast to matrices
  mat <- cast_to_matrix(targets, bin ~ sample, "rawLR")
  mat_short <- if (isTRUE(short_fragment_track)) cast_to_matrix(targets, bin ~ sample, "rawLR_short") else NULL

  # 8. Get bin lists
  target_template <- reference$target_template
  targetbins <- get_bins_by_type(target_template, TRUE, mat$bin)
  backgroundbins <- get_bins_by_type(target_template, FALSE, mat$bin)

  # 9. Perform PCA for latent factors
  tpca <- perform_pca_on_bins(mat, targetbins)
  bgpca <- perform_pca_on_bins(mat, backgroundbins)
  tpca_short <- if (is.null(mat_short)) NULL else perform_pca_on_bins(mat_short, targetbins)
  bgpca_short <- if (is.null(mat_short)) NULL else perform_pca_on_bins(mat_short, backgroundbins)

  # 10. Prepare metadata
  bins_meta <- prepare_bin_metadata(targets)
  valid_bins <- extract_valid_bins(mat)

  list(
    tpca = tpca,
    tpca_short = tpca_short,
    bgpca = bgpca,
    bgpca_short = bgpca_short,
    bins_meta = bins_meta,
    valid_bins = valid_bins,
    short_fragment_track = isTRUE(short_fragment_track)
  )
}

#' Normalize Sample Data
#'
#' Normalizes the query sample: one joint robust fit of the reference median, a GC spline and the reference components.
#'
#' @param targets Query sample data (data.table).
#' @param reference_pca PCA results from compute_reference_pca.
#' @param correction String indicating the method: "optim" (L1+TV) or "rlm" (Robust LM)
#' @return Normalized targets.
#' @importFrom stats predict median
#' @noRd
normalize_sample <- function(targets, reference_pca, correction = "optim") {
  # 1. Filter and prepare targets
  targets <- targets[bin %in% reference_pca$valid_bins]
  if (nrow(targets) == 0) {
    stop("No bin passed the coverage filter of the reference samples; no depth profile can be measured.", call. = FALSE)
  }
  targets <- merge(targets, reference_pca$bins_meta, by = "bin", all.x = TRUE)

  # The short-fragment track only when the reference was built with it (research option, off by default);
  # otherwise its columns are present and NA.
  short <- isTRUE(reference_pca$short_fragment_track)
  tracks <- if (short) c("rawLR", "rawLR_short") else "rawLR"

  # 2. Calculate log ratios
  targets <- calculate_logr(targets, "count", "rawLR")
  if (short) targets <- calculate_logr(targets, "count_short", "rawLR_short") else targets <- data.table::copy(targets)[, rawLR_short := NA_real_]

  # 3. Median correct to backbone
  for (tr in tracks) targets <- median_correct_backbone(targets, tr)

  # 4. Nothing reference-derived is subtracted here: the reference median, GC and the components are fitted jointly
  # in step 6. Missing values take the bin's reference median.
  targets[!is.finite(rawLR) & is.finite(refmedian), rawLR := refmedian]
  if (short) targets[!is.finite(rawLR_short) & is.finite(refmedian_short), rawLR_short := refmedian_short]

  # 5. Impute any value still missing
  for (tr in tracks) targets <- impute_missing_logr(targets, tr)

  # 6. Apply normalization corrections (targets)
  targets <- apply_normalization_corrections(targets, reference_pca$tpca,
                                             "rawLR", "log2", TRUE, correction)
  fitted_components <- attr(targets, "fitted_components")
  targets <- apply_normalization_corrections(targets, reference_pca$tpca_short,
                                             "rawLR_short", "log2_short", TRUE, correction)

  # 7. Apply normalization corrections (background)
  targets <- apply_normalization_corrections(targets, reference_pca$bgpca,
                                             "rawLR", "log2", FALSE, correction)
  targets <- apply_normalization_corrections(targets, reference_pca$bgpca_short,
                                             "rawLR_short", "log2_short", FALSE, correction)

  # 8. Clamp values
  targets <- clamp_logr_values(targets, "log2", -5, 7)
  if (short) targets <- clamp_logr_values(targets, "log2_short", -4, 7) else targets <- data.table::copy(targets)[, log2_short := NA_real_]

  # 9. Sort genomically
  targets <- sort_genomically(targets)
  data.table::setattr(targets, "fitted_components", fitted_components)

  return(targets)
}
