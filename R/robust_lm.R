#' Robust Linear Regression by Iteratively Reweighted Least Squares
#'
#' M-estimation with Huber's weight function, as used by the `correction = "rlm"` path of the normalisation: an
#' ordinary least-squares start, then weighted least squares with weights `min(1, k / |r / s|)`, the scale `s` being the
#' median absolute residual divided by 0.6745 and re-estimated at every iteration, until the relative change of the
#' residual vector falls below `acc` or `maxit` iterations are reached. Defaults follow the published Huber
#' M-estimator with `k = 1.345`; agreement with `MASS::rlm` is tested black-box in `tests/testthat/test-robust-lm.R`.
#'
#' @param x Design matrix (with an intercept column if wanted).
#' @param y Response vector.
#' @param k Huber tuning constant.
#' @param acc Convergence tolerance on the relative change of the residuals.
#' @param maxit Maximum number of iterations.
#' @param weights Case weights multiplied into the Huber weights (`NULL`: all 1, the unweighted fit).
#' @return A list of class `jumble_robust_lm` with `coefficients` (NA for aliased columns), `weights`, `scale`,
#'   `iterations` and `converged`.
#' @noRd
robust_lm_fit <- function(x, y, k = 1.345, acc = 1e-4, maxit = 20, weights = NULL) {
  x <- as.matrix(x)
  ok <- stats::complete.cases(x, y)
  x <- x[ok, , drop = FALSE]; y <- y[ok]
  cw <- if (is.null(weights)) NULL else weights[ok]                # case weights (NULL: all 1, the unweighted fit)
  if (nrow(x) <= ncol(x)) stop("robust_lm_fit: needs more observations than coefficients")
  fit <- if (is.null(cw)) stats::lm.fit(x, y) else stats::lm.wfit(x, y, cw)
  coef <- fit$coefficients
  resid <- fit$residuals
  converged <- FALSE
  iterations <- 0L
  w <- rep(1, length(y))
  for (iterations in seq_len(maxit)) {
    scale <- stats::median(abs(resid)) / 0.6745
    if (scale == 0) { converged <- TRUE; break }
    u <- resid / scale
    w <- pmin(1, k / pmax(abs(u), .Machine$double.eps))
    fit <- stats::lm.wfit(x, y, if (is.null(cw)) w else w * cw)
    coef <- fit$coefficients
    resid_new <- fit$residuals
    conv <- sqrt(sum((resid_new - resid)^2) / max(1e-20, sum(resid^2)))
    resid <- resid_new
    if (conv < acc) { converged <- TRUE; break }
  }
  structure(list(coefficients = coef, weights = w, scale = stats::median(abs(resid)) / 0.6745,
                 iterations = iterations, converged = converged), class = "jumble_robust_lm")
}

#' Fit the Robust Regression from a Formula
#' @param formula Model formula.
#' @param data A data.frame or data.table.
#' @param subset Logical or integer index of training rows.
#' @return A `jumble_robust_lm` object with the `terms` needed to predict on new data.
#' @noRd
robust_lm <- function(formula, data, subset = NULL, ...) {
  data <- as.data.frame(data)
  mf <- stats::model.frame(formula, data, na.action = stats::na.pass)
  x <- stats::model.matrix(stats::terms(mf), mf)
  y <- stats::model.response(mf)
  if (!is.null(subset)) { x <- x[subset, , drop = FALSE]; y <- y[subset] }
  fit <- robust_lm_fit(x, y, ...)
  fit$terms <- stats::delete.response(stats::terms(mf))
  fit
}

#' Predict from a Robust Regression Fit
#' @param object A `jumble_robust_lm` object from [robust_lm()].
#' @param newdata Data to predict on.
#' @return Numeric vector of fitted values.
#' @noRd
predict_robust_lm <- function(object, newdata) {
  mf <- stats::model.frame(object$terms, as.data.frame(newdata), na.action = stats::na.pass)
  x <- stats::model.matrix(object$terms, mf)
  coef <- object$coefficients
  coef[is.na(coef)] <- 0
  as.numeric(x %*% coef)
}
