# JumbleHRD: the bundled copy-number HRD score. The model is a logistic regression carried as coefficients in this
# source file (not a binary blob), evaluated through the model container of R/model_container.R. Its development is
# documented in docs/METHODS.md section 6.6.

#' Cancer types JumbleHRD was trained for
#'
#' The four types of the training cohort. \code{"Breast"} is the reference level of the type terms.
#' @return A character vector.
#' @examples
#' jumble_hrd_cancer_types()
#' @export
jumble_hrd_cancer_types <- function() c("Breast", "Ovary", "Pancreas", "Prostate")

# Features of the hrd slot, feature set version 5: for each within-arm variability area (R/cn_variability.R), the
# log area per unit tumour DNA fraction, and the cancer type as indicator columns against Breast. There is no
# separate fraction term: writing the fraction's coefficient as minus the sum of the area coefficients makes a
# change of tumour content cancel identically, and that constraint is imposed here by the choice of features rather
# than hoped for after fitting (see 6.6). Feature sets 2 to 4 are gone, so a model built for any of them is refused.
HRD_FEATURE_NAMES <- c(
  "z_var_gain", "z_var_loss", "z_var_focal_gain", "z_var_focal_loss",
  "type_Ovary", "type_Pancreas", "type_Prostate"
)

# Coefficients of the logistic model on the logit scale, fitted on Hartwig whole genomes (DAR-523; one per donor;
# breast, ovary, pancreas, prostate; microsatellite-unstable samples excluded) against CHORD class, 2026-11-02, on
# the areas as R/cn_variability.R computes them (arms with fewer than three bins not measured). See docs/METHODS.md 6.6.
JUMBLE_HRD_COEFFICIENTS <- c(
  "(Intercept)"       = -34.7164018327,
  "z_var_gain"        = 3.24549315074,
  "z_var_loss"        = 3.99072066802,
  "z_var_focal_gain"  = -1.58750239051,
  "z_var_focal_loss"  = 0.307622393185,
  "type_Ovary"        = 1.85726212927,
  "type_Pancreas"     = 1.88503438382,
  "type_Prostate"     = -0.809830471546
)

# Below this tumour DNA fraction the score is not reported: the areas carry too little signal to support one.
HRD_FRACTION_FLOOR <- 0.05

# Below this fraction the score still orders samples but is not calibrated: a sample's own score falls steeply as
# its tumour content drops. It is not corrected inside the package because the
# correction depends on the assay: how the measured areas scale with the fraction differs between platforms.
HRD_CALIBRATION_FLOOR <- 0.10

#' The bundled JumbleHRD model
#'
#' JumbleHRD is a logistic model of homologous-recombination deficiency from copy-number data alone: the four
#' within-arm variability areas of \code{compute_cn_variability()}, the assumed tumour DNA fraction and the
#' cancer type. It was trained on whole genomes against an independent classification of the samples and is
#' evaluated here through \code{\link{predict_jumble_model}}, so no modelling package is needed at run time.
#'
#' The score is a probability between 0 and 1. Jumble reports it across the sweep of assumed tumour DNA fractions and
#' across the cancer types.
#'
#' @section Training data:
#' The model carries fitted coefficients only. All underlying data used to fit the JumbleHRD model that falls under access control is available from Hartwig Medical Database (https://doi.org/10.83228/hmdb-hg38) approved by the independent data access board of Hartwig Medical Foundation and shared under DAR-523. The clinical and genomic data stored in the Hartwig Medical Database are collected with consent for research and data linkage with the Netherlands Cancer Registry (NCR).
#'
#' @section Inputs and coefficients:
#' The features are the log area per unit tumour DNA fraction for each of the four areas,
#' \code{log1p(var_*) - log(fraction)}, and the cancer type as indicators against Breast; there is no separate
#' fraction term, so the fraction enters as minus the sum of the four area coefficients (5.956) times its log, and a
#' change of tumour content cancels by construction. The coefficients are in \code{R/hrd_model.R} and in the
#' published file \code{inst/extdata/jumble_hrd_model.json} (\code{\link{read_jumble_model_json}}); the model's
#' digest is \code{jumble_hrd_model()$digest}, recorded as \code{jumble_hrd_digest} in every run manifest.
#'
#' @section Training cohort:
#' Fitted 2026-11-02 on whole genomes of breast, ovary, pancreas and prostate cancers against an independent
#' classification of homologous-recombination status, microsatellite-unstable samples excluded. Below a fraction of
#' 0.05 no score is given; from 0.05 to 0.10 the score orders samples but is not on the same scale, and
#' \code{calibrated} is \code{FALSE}. The four types are the types it was fitted for; it was fitted on whole genomes.
#'
#' @return A \code{jumble_model} container for slot \code{hrd}.
#' @seealso \code{\link{compute_jumble_hrd}} for the score table, \code{docs/METHODS.md} section 6.6.
#' @examples
#' m <- jumble_hrd_model()
#' m$feature_set_version
#' @export
jumble_hrd_model <- function() {
  new_jumble_model(
    slot = "hrd", class = "logistic",
    features = setdiff(names(JUMBLE_HRD_COEFFICIENTS), "(Intercept)"),
    payload = list(coefficients = JUMBLE_HRD_COEFFICIENTS),
    provenance = list(
      name = "JumbleHRD",
      training_data = "Hartwig Medical Foundation DAR-523 whole genomes, one sample per donor",
      cancer_types = jumble_hrd_cancer_types(),
      fitted = "2026-11-02"
    ),
    output = "score"
  )
}

#' Features of JumbleHRD for one fraction and cancer type
#'
#' Builds the one-row feature frame the model expects from a variability table.
#'
#' @param variability One-row table from \code{compute_cn_variability()}.
#' @param fraction Assumed tumour DNA fraction.
#' @param cancer_type One of \code{\link{jumble_hrd_cancer_types}}.
#' @return A one-row data frame with the features of the model's feature set.
#' @noRd
jumble_hrd_features <- function(variability, fraction, cancer_type) {
  cancer_type <- match.arg(cancer_type, jumble_hrd_cancer_types())
  lt <- log(fraction)
  out <- data.frame(
    z_var_gain       = log1p(variability$var_gain[1]) - lt,
    z_var_loss       = log1p(variability$var_loss[1]) - lt,
    z_var_focal_gain = log1p(variability$var_focal_gain[1]) - lt,
    z_var_focal_loss = log1p(variability$var_focal_loss[1]) - lt
  )
  for (ct in setdiff(jumble_hrd_cancer_types(), "Breast")) {
    out[[paste0("type_", ct)]] <- as.numeric(cancer_type == ct)
  }
  out
}

#' The JumbleHRD score table
#'
#' The score over a sweep of assumed tumour DNA fractions and over the cancer types the model was trained for
#' (see \code{\link{jumble_hrd_model}}); it is read at the sample's fraction and cancer type.
#'
#' @param variability One-row table from \code{compute_cn_variability()}.
#' @param fractions Assumed tumour DNA fractions, at least one, each in (0, 1] (default: 0.01 to 1.00 by 0.01, as the
#'   copy-number feature table).
#' @param model Model container for slot \code{hrd} (default: the bundled \code{\link{jumble_hrd_model}}).
#' @return A data.table with \code{fraction}, one column per cancer type (\code{NA} below a fraction of 0.05, and at
#'   every fraction when an area is \code{NA}, as when no arm is measured) and \code{calibrated} (\code{FALSE} below a
#'   fraction of 0.10).
#' @examples
#' v <- data.table::data.table(var_gain = 120, var_loss = 90, var_focal_gain = 20, var_focal_loss = 15)
#' compute_jumble_hrd(v, fractions = c(0.3, 0.6))
#' @export
compute_jumble_hrd <- function(variability, fractions = seq_len(100) / 100, model = jumble_hrd_model()) {
  needed <- c("var_gain", "var_loss", "var_focal_gain", "var_focal_loss")
  missing_cols <- setdiff(needed, names(variability))
  if (length(missing_cols)) {
    stop("variability lacks column(s): ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  if (nrow(variability) != 1) stop("variability must have one row; it has ", nrow(variability), call. = FALSE)
  fractions <- as.numeric(fractions)
  if (length(fractions) == 0 || any(!is.finite(fractions) | fractions <= 0 | fractions > 1)) {
    stop("fractions must be at least one number, each in (0, 1].", call. = FALSE)
  }
  out <- data.table::data.table(fraction = fractions)
  at <- round(fractions, 10)                   # a fraction built by seq() as 0.0999... is 0.10 for the floors
  below <- at < HRD_FRACTION_FLOOR
  missing_area <- anyNA(vapply(needed, function(a) as.numeric(variability[[a]][1]), numeric(1)))
  for (ct in jumble_hrd_cancer_types()) {
    v <- if (missing_area) rep(NA_real_, length(fractions)) else
      as.numeric(predict_jumble_model(model, hrd_feature_grid(variability, fractions, ct)))
    v[below] <- NA_real_                       # not reported below the floor
    out[, (ct) := v]
  }
  out[, calibrated := at >= HRD_CALIBRATION_FLOOR]
  out[]
}

#' The feature frame for a sweep of fractions at one cancer type
#'
#' @param variability One-row table from \code{compute_cn_variability()}.
#' @param fractions Assumed tumour DNA fractions.
#' @param cancer_type One of \code{\link{jumble_hrd_cancer_types}}.
#' @return A data frame, one row per fraction, with the features of the \code{hrd} slot.
#' @noRd
hrd_feature_grid <- function(variability, fractions, cancer_type) {
  as.data.frame(data.table::rbindlist(lapply(fractions, function(f)
    jumble_hrd_features(variability, f, cancer_type))))
}

#' Score of a Supplied Model
#'
#' Applies a model supplied through \code{run_jumble(hrd_model_file = )} to the same features as JumbleHRD, over the
#' same sweep of assumed tumour DNA fractions and the same cancer types, and writes it as
#' \code{<sample>.custom_hrd.csv}. The model may be a container for the \code{hrd} slot, a plain function of the
#' feature data frame, or a fitted object evaluated through \code{predict()}. The score is reported as the model
#' gives it; when an area is \code{NA} (no arm measured) the model is not called and the score is \code{NA}.
#'
#' @param variability One-row table from \code{compute_cn_variability()}.
#' @param model The supplied model.
#' @param fractions Assumed tumour DNA fractions.
#' @return A data.table with \code{fraction} and one column per cancer type, or \code{NULL} without a model.
#' @noRd
compute_custom_hrd <- function(variability, model, fractions = seq_len(100) / 100) {
  if (is.null(model)) return(NULL)
  out <- data.table::data.table(fraction = as.numeric(fractions))
  areas <- vapply(c("var_gain", "var_loss", "var_focal_gain", "var_focal_loss"),
                  function(a) as.numeric(variability[[a]][1]), numeric(1))
  for (ct in jumble_hrd_cancer_types()) {
    # a missing area (no arm measured) gives no score, and the model is not called
    out[, (ct) := if (anyNA(areas)) NA_real_ else apply_hrd_model(model, hrd_feature_grid(variability, fractions, ct))]
  }
  out[]
}

#' Apply a Supplied Model to the HRD Features
#'
#' The model receives a data frame with the features of \code{jumble_model_slots()$hrd} and selects its own columns
#' by name, so a model that uses a subset works unchanged.
#'
#' @param model Model container, function, fitted object, or NULL.
#' @param feats Data frame of features, one row per prediction.
#' @return Numeric vector of scores, or NULL if no model was supplied.
#' @noRd
apply_hrd_model <- function(model, feats) {
  if (is.null(model)) return(NULL)
  if (inherits(model, "randomForest") && !requireNamespace("randomForest", quietly = TRUE)) {
    stop("Package 'randomForest' is required to use the supplied hrd_model.", call. = FALSE)
  }
  feats_df <- as.data.frame(feats, check.names = FALSE)

  if (inherits(model, "jumble_model")) {
    if (!identical(model$slot, "hrd")) {
      stop("hrd_model container has slot '", model$slot, "'; expected 'hrd'", call. = FALSE)
    }
    return(as.numeric(predict_jumble_model(model, feats_df)))
  }

  if (is.function(model)) return(as.numeric(model(feats_df)))

  pred <- tryCatch(predict(model, newdata = feats_df, type = "prob"), error = function(e) NULL)
  if (!is.null(pred) && (is.data.frame(pred) || is.matrix(pred))) {
    col_names <- colnames(pred)
    priority <- c("HRD", "Pos", "1")
    match_idx <- which(toupper(col_names) %in% toupper(priority))
    if (length(match_idx) > 0) {
      best <- match_idx[which.min(match(toupper(col_names[match_idx]), toupper(priority)))]
      return(as.numeric(pred[, best]))
    }
    return(as.numeric(pred[, min(2, ncol(pred))]))
  }

  as.numeric(predict(model, newdata = feats_df))
}
