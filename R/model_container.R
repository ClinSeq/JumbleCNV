# Model container: a learned model carried as data and predicted by package code, so that prediction does not need the
# randomForest package (GPL) (tests/testthat/test-licences.R guards the dependencies). One file format serves an open basic model and a closed one
# supplied by a consumer. Exporters read fitted objects (a randomForest) at export time only.

MODEL_CONTAINER_VERSION <- "1"

#' Model slots and the feature sets the package provides for them
#'
#' A model file is built for one slot and one version of that slot's feature set. The package computes the features;
#' the model maps them to a score. A model whose slot, feature-set version or feature names do not match what this
#' package provides is refused by \code{\link{validate_jumble_model}}.
#'
#' @return A named list, one element per slot, each with \code{feature_set_version}, \code{features}, \code{output}
#'   (\code{"fraction"} or \code{"score"}) and \code{description}.
#' @examples
#' names(jumble_model_slots())
#' jumble_model_slots()$hrd$features
#' @export
jumble_model_slots <- function() {
  list(
    hrd = list(
      feature_set_version = "5", features = HRD_FEATURE_NAMES, output = "score",
      description = paste("score or positive-class probability from the within-arm variability areas per unit",
                          "tumor DNA fraction and the cancer type; the package provides JumbleHRD",
                          "(?jumble_hrd_model)"))
  )
}

#' Build a model container
#'
#' Constructs a \code{jumble_model}: a learned model stored as plain data (coefficients, or trees as tables) that
#' \code{\link{predict_jumble_model}} evaluates in base R. Fitted objects from other packages are converted by
#' \code{\link{export_linear_model}} and \code{\link{export_random_forest}}; this constructor is for models fitted
#' elsewhere.
#'
#' @param slot Slot name; see \code{\link{jumble_model_slots}}.
#' @param class \code{"linear"}, \code{"logistic"} or \code{"forest"}.
#' @param features Character vector of feature names used by the model, in payload order; each must be a feature the
#'   slot provides.
#' @param payload For \code{linear} and \code{logistic}: \code{list(coefficients = c("(Intercept)" = ..., <feature> = ...))},
#'   stored as doubles.
#'   For \code{forest}: \code{list(type = "regression" | "classification", trees = list(...), classes, positive)}, each
#'   tree a list of equal-length vectors \code{left}, \code{right} (child node indices, both greater than the node's own
#'   index), \code{split_var} (index into \code{features}; \code{0} marks a leaf), \code{split_point} (go left when the
#'   feature is less than or equal to it) and \code{prediction} (leaf value: the response for regression, the class index
#'   for classification). A regression forest predicts the mean over trees; a classification forest the fraction of
#'   trees whose leaf is the \code{positive} class.
#' @param provenance A list of free-form notes (training data as a cohort-level description, date, fitter, version).
#'   Never per-sample data.
#' @param output \code{"fraction"} or \code{"score"}; defaults to the slot's.
#' @return A validated \code{jumble_model}, with a digest over its defining fields.
#' @examples
#' m <- new_jumble_model("hrd", "linear", c("z_var_focal_gain", "z_var_loss"),
#'                       list(coefficients = c("(Intercept)" = 1, z_var_focal_gain = -0.5, z_var_loss = 2)))
#' predict_jumble_model(m, data.frame(z_var_focal_gain = 2, z_var_loss = 3))
#' @export
new_jumble_model <- function(slot, class, features, payload, provenance = list(), output = NULL) {
  slots <- jumble_model_slots()
  if (!is.character(slot) || length(slot) != 1 || !slot %in% names(slots)) {
    stop("unknown slot; see names(jumble_model_slots())", call. = FALSE)
  }
  spec <- slots[[slot]]
  if (is.na(spec$feature_set_version)) {
    stop("slot '", slot, "' has no feature set yet; no model can be built for it", call. = FALSE)
  }
  # coefficients as doubles without a negative zero, as JSON reads them back
  if (is.list(payload) && length(class) == 1 && class %in% c("linear", "logistic") && is.numeric(payload$coefficients)) {
    payload$coefficients <- payload$coefficients + 0
  }
  model <- list(
    container_version = MODEL_CONTAINER_VERSION,
    slot = slot,
    class = class,
    features = as.character(features),
    feature_set_version = spec$feature_set_version,
    output = if (is.null(output)) spec$output else output,
    provenance = provenance,
    payload = payload
  )
  model$digest <- model_digest(model)
  class(model) <- "jumble_model"
  validate_jumble_model(model)
}

#' Digest over the fields that define a model's predictions
#'
#' The md5 of a text form of the fields, as UTF-8 lines each ended by a line feed: one line per element, with its path,
#' type, name and value, doubles at 15 significant digits. The same model gives the same digest on every R version and
#' platform.
#' @noRd
model_digest <- function(model) {
  core <- unclass(model)[c("container_version", "slot", "class", "features", "feature_set_version", "output", "payload")]
  md5_of_lines(model_text(core))
}

#' Text form of a model's fields, for its digest
#' @noRd
model_text <- function(x, path = "") {
  if (is.null(x)) return(paste0(path, "\tNULL"))
  if (is.factor(x)) x <- as.character(x)
  if (is.list(x)) {
    nm <- names(x)
    if (is.null(nm)) nm <- rep("", length(x))
    parts <- lapply(seq_along(x), function(i) model_text(x[[i]], paste0(path, "/", i, ":", nm[i])))
    return(c(paste0(path, "\tlist\t", length(x)), unlist(parts, use.names = FALSE)))
  }
  header <- paste0(path, "\t", typeof(x), "\t", length(x))
  if (length(x) == 0) return(header)
  value <- if (is.double(x)) sprintf("%.15g", x) else if (is.character(x)) encodeString(x) else as.character(x)
  value[is.na(x)] <- "NA"
  nm <- names(x)
  c(header, paste0(path, "\t", if (is.null(nm)) "" else encodeString(nm), "\t", value))
}

#' Validate a model container
#'
#' Checks the structure, that the slot and feature set are ones this package provides, that the payload is well
#' formed for its class (trees terminate: child indices exceed the parent's) and that the digest matches.
#'
#' @param model A \code{jumble_model}.
#' @return The model, invisibly; an error otherwise.
#' @examples
#' m <- export_linear_model(c("(Intercept)" = 1, z_var_loss = 0.5), "hrd")
#' validate_jumble_model(m)
#' m$payload$coefficients[["z_var_loss"]] <- 0
#' try(validate_jumble_model(m))  # digest mismatch
#' @export
validate_jumble_model <- function(model) {
  if (!inherits(model, "jumble_model")) stop("not a jumble_model", call. = FALSE)
  needed <- c("container_version", "slot", "class", "features", "feature_set_version", "output", "provenance",
              "payload", "digest")
  missing_fields <- setdiff(needed, names(model))
  if (length(missing_fields)) stop("model lacks field(s): ", paste(missing_fields, collapse = ", "), call. = FALSE)
  if (!identical(model$container_version, MODEL_CONTAINER_VERSION)) {
    stop("model container version ", model$container_version, " is not supported by this package (version ",
         MODEL_CONTAINER_VERSION, ")", call. = FALSE)
  }
  slots <- jumble_model_slots()
  if (!is.character(model$slot) || length(model$slot) != 1 || !model$slot %in% names(slots)) {
    stop("unknown slot '", model$slot, "'", call. = FALSE)
  }
  spec <- slots[[model$slot]]
  if (is.na(spec$feature_set_version) || !identical(model$feature_set_version, spec$feature_set_version)) {
    stop("model built for feature set version ", model$feature_set_version, " of slot '", model$slot,
         "'; this package provides version ", spec$feature_set_version, call. = FALSE)
  }
  f <- model$features
  if (!is.character(f) || length(f) == 0 || anyNA(f) || anyDuplicated(f)) {
    stop("features must be distinct names", call. = FALSE)
  }
  unknown <- setdiff(f, spec$features)
  if (length(unknown)) {
    stop("feature(s) not provided by slot '", model$slot, "': ", paste(unknown, collapse = ", "), call. = FALSE)
  }
  if (!is.character(model$class) || length(model$class) != 1 || !model$class %in% c("linear", "logistic", "forest")) {
    stop("unknown model class '", model$class, "'", call. = FALSE)
  }
  if (!model$output %in% c("fraction", "score")) stop("output must be 'fraction' or 'score'", call. = FALSE)
  if (model$class %in% c("linear", "logistic")) {
    coefs <- model$payload$coefficients
    if (!is.numeric(coefs) || is.null(names(coefs)) || anyNA(coefs) || !setequal(names(coefs), c("(Intercept)", f)) ||
        length(coefs) != length(f) + 1) {
      stop("linear and logistic models need numeric coefficients named '(Intercept)' and one per feature", call. = FALSE)
    }
  } else {
    validate_forest_payload(model$payload, length(f))
  }
  if (!identical(model$digest, model_digest(model))) {
    stop("digest mismatch: the model was altered after it was built", call. = FALSE)
  }
  invisible(model)
}

#' @noRd
validate_forest_payload <- function(payload, n_features) {
  if (!is.list(payload) || !identical(payload$type, "regression") && !identical(payload$type, "classification")) {
    stop("forest payload needs type 'regression' or 'classification'", call. = FALSE)
  }
  trees <- payload$trees
  if (!is.list(trees) || length(trees) == 0) stop("forest payload needs at least one tree", call. = FALSE)
  n_classes <- NA_integer_
  if (payload$type == "classification") {
    if (!is.character(payload$classes) || length(payload$classes) < 2 || anyDuplicated(payload$classes) ||
        !is.character(payload$positive) || length(payload$positive) != 1 || !payload$positive %in% payload$classes) {
      stop("a classification forest needs 'classes' (two or more) and a 'positive' class among them", call. = FALSE)
    }
    n_classes <- length(payload$classes)
  }
  for (k in seq_along(trees)) {
    tr <- trees[[k]]
    cols <- c("left", "right", "split_var", "split_point", "prediction")
    if (!is.list(tr) || !all(cols %in% names(tr))) stop("tree ", k, " lacks a column", call. = FALSE)
    n <- length(tr$left)
    if (n < 1 || any(lengths(tr[cols]) != n)) stop("tree ", k, " has columns of unequal length", call. = FALSE)
    node <- seq_len(n)
    for (ix in c("left", "right", "split_var")) {
      v <- tr[[ix]]
      if (!is.numeric(v) || any(!is.na(v) & v != round(v))) stop("tree ", k, ": ", ix, " must hold whole numbers", call. = FALSE)
    }
    leaf <- tr$split_var == 0
    if (anyNA(leaf)) stop("tree ", k, ": split_var has NA", call. = FALSE)
    if (any(!leaf & (tr$split_var < 1 | tr$split_var > n_features))) {
      stop("tree ", k, ": split variable outside the feature set", call. = FALSE)
    }
    if (any(!leaf & (is.na(tr$split_point) | !is.finite(tr$split_point)))) {
      stop("tree ", k, ": a split without a finite split point", call. = FALSE)
    }
    if (any(!leaf & (is.na(tr$left) | is.na(tr$right) | tr$left <= node | tr$right <= node | tr$left > n | tr$right > n))) {
      stop("tree ", k, ": child indices must exceed the node's index and stay within the tree", call. = FALSE)
    }
    if (any(leaf & (is.na(tr$prediction) | !is.finite(tr$prediction)))) {
      stop("tree ", k, ": a leaf without a finite prediction", call. = FALSE)
    }
    if (payload$type == "classification" &&
        any(leaf & (tr$prediction != round(tr$prediction) | tr$prediction < 1 | tr$prediction > n_classes))) {
      stop("tree ", k, ": leaf predictions of a classification forest are class indices", call. = FALSE)
    }
  }
  invisible(TRUE)
}

#' Predict from a model container
#'
#' Evaluates a \code{jumble_model} on new feature values in base R: a linear model as intercept plus weighted
#' features, a logistic model through the inverse logit, a forest by walking each tree (left when the feature is less
#' than or equal to the split point) and averaging leaf values (regression) or taking the fraction of trees voting
#' the positive class (classification). A row with a missing feature value predicts \code{NA}.
#'
#' @param model A \code{jumble_model}.
#' @param newdata A data frame or list holding every feature named in \code{model$features}.
#' @return A numeric vector, one value per row of \code{newdata}.
#' @examples
#' m <- export_linear_model(c("(Intercept)" = 1, z_var_gain = 0.5, z_var_loss = 0.5), "hrd")
#' predict_jumble_model(m, data.frame(z_var_gain = 1, z_var_loss = 4))
#' @export
predict_jumble_model <- function(model, newdata) {
  validate_jumble_model(model)
  X <- model_feature_matrix(model, newdata)
  switch(model$class,
    linear = linear_predict(model, X),
    logistic = stats::plogis(linear_predict(model, X)),
    forest = forest_predict(model$payload, X)
  )
}

#' @noRd
model_feature_matrix <- function(model, newdata) {
  if (is.null(newdata)) stop("newdata is NULL", call. = FALSE)
  missing_features <- setdiff(model$features, names(newdata))
  if (length(missing_features)) {
    stop("newdata lacks feature(s): ", paste(missing_features, collapse = ", "), call. = FALSE)
  }
  # numeric, or wholly missing
  not_numeric <- model$features[!vapply(model$features, function(f) {
    v <- newdata[[f]]
    is.numeric(v) || (is.logical(v) && all(is.na(v)))
  }, logical(1))]
  if (length(not_numeric)) stop("feature(s) not numeric: ", paste(not_numeric, collapse = ", "), call. = FALSE)
  cols <- lapply(model$features, function(f) as.numeric(newdata[[f]]))
  n <- unique(lengths(cols))
  if (length(n) != 1) stop("features of unequal length", call. = FALSE)
  X <- matrix(unlist(cols), nrow = n, ncol = length(cols))
  colnames(X) <- model$features
  X
}

#' @noRd
linear_predict <- function(model, X) {
  coefs <- model$payload$coefficients
  as.numeric(coefs[["(Intercept)"]] + X %*% coefs[model$features])
}

#' @noRd
walk_tree <- function(tree, x) {
  node <- 1L
  repeat {
    sv <- tree$split_var[node]
    if (sv == 0L) return(tree$prediction[node])
    node <- if (x[sv] <= tree$split_point[node]) tree$left[node] else tree$right[node]
  }
}

#' @noRd
forest_predict <- function(payload, X) {
  trees <- payload$trees
  positive_index <- if (payload$type == "classification") match(payload$positive, payload$classes) else NA_integer_
  out <- numeric(nrow(X))
  for (i in seq_len(nrow(X))) {
    x <- X[i, ]
    if (anyNA(x)) {
      out[i] <- NA_real_
      next
    }
    leaves <- vapply(trees, walk_tree, numeric(1), x = x)
    out[i] <- if (payload$type == "regression") mean(leaves) else mean(leaves == positive_index)
  }
  out
}

#' Write and read model containers
#'
#' A model container is stored as an RDS file holding the \code{jumble_model} object. Reading validates it (structure,
#' slot and feature-set match, digest).
#'
#' @param model A \code{jumble_model}.
#' @param path File path.
#' @return \code{write_jumble_model()} returns the path invisibly; \code{read_jumble_model()} the validated model.
#' @examples
#' f <- tempfile(fileext = ".RDS")
#' write_jumble_model(export_linear_model(c("(Intercept)" = 1, z_var_focal_gain = 2), "hrd"), f)
#' read_jumble_model(f)$class
#' @export
write_jumble_model <- function(model, path) {
  validate_jumble_model(model)
  saveRDS(model, path)
  invisible(path)
}

#' @rdname write_jumble_model
#' @export
read_jumble_model <- function(path) {
  if (!is.character(path) || length(path) != 1 || !file.exists(path)) stop("model file not found: ", path, call. = FALSE)
  model <- readRDS(path)
  if (!inherits(model, "jumble_model")) stop("not a jumble_model file: ", path, call. = FALSE)
  validate_jumble_model(model)
  model
}

#' @export
print.jumble_model <- function(x, ...) {
  cat("jumble_model: slot '", x$slot, "' (feature set ", x$feature_set_version, "), class '", x$class, "', output '",
      x$output, "'\n", sep = "")
  cat("features (", length(x$features), "): ", paste(x$features, collapse = ", "), "\n", sep = "")
  if (x$class == "forest") {
    cat("forest: ", x$payload$type, ", ", length(x$payload$trees), " trees",
        if (x$payload$type == "classification") paste0(", positive class '", x$payload$positive, "'") else "", "\n", sep = "")
  }
  if (length(x$provenance)) {
    cat("provenance: ", paste(names(x$provenance), unlist(lapply(x$provenance, function(v) paste(format(v), collapse = " "))),
                              sep = " = ", collapse = "; "), "\n", sep = "")
  }
  cat("digest: ", x$digest, "\n", sep = "")
  invisible(x)
}

#' Export a linear or logistic model to a container
#'
#' @param coefficients Named numeric vector or list with \code{"(Intercept)"} and one entry per feature.
#' @param slot Slot name; see \code{\link{jumble_model_slots}}.
#' @param logistic If \code{TRUE} the prediction passes through the inverse logit.
#' @inheritParams new_jumble_model
#' @return A \code{jumble_model}.
#' @examples
#' export_linear_model(c("(Intercept)" = 1, z_var_gain = 0.5, z_var_loss = 0.5, z_var_focal_gain = -0.25), "hrd")
#' @export
export_linear_model <- function(coefficients, slot, logistic = FALSE, provenance = list(), output = NULL) {
  coefficients <- unlist(coefficients)
  if (!is.numeric(coefficients) || is.null(names(coefficients)) || !"(Intercept)" %in% names(coefficients)) {
    stop("coefficients must be named and include '(Intercept)'", call. = FALSE)
  }
  features <- setdiff(names(coefficients), "(Intercept)")
  new_jumble_model(slot, if (isTRUE(logistic)) "logistic" else "linear", features,
                   list(coefficients = coefficients[c("(Intercept)", features)]), provenance, output)
}

#' Export a fitted randomForest to a container
#'
#' Reads the trees of a fitted \code{randomForest} object through \code{randomForest::getTree()} and stores them as
#' plain tables, so that prediction does not need the \pkg{randomForest} package (GPL). Only numeric predictors are
#' supported. Regression forests predict the mean over trees, as \code{predict.randomForest} does; classification
#' forests the vote fraction of the positive class, as \code{predict(type = "prob")} does.
#'
#' @param rf A fitted \code{randomForest} with its forest kept.
#' @param slot Slot name; see \code{\link{jumble_model_slots}}.
#' @param positive For a classification forest, the class whose vote fraction is the output; defaults to the last
#'   class level.
#' @inheritParams new_jumble_model
#' @return A \code{jumble_model} of class \code{"forest"}.
#' @examples
#' if (requireNamespace("randomForest", quietly = TRUE)) {
#'   set.seed(1)
#'   f <- c("z_var_gain", "z_var_loss", "z_var_focal_gain")
#'   X <- as.data.frame(matrix(runif(300), ncol = 3, dimnames = list(NULL, f)))
#'   y <- 2 + X$z_var_loss - X$z_var_focal_gain + rnorm(100, sd = 0.1)
#'   rf <- randomForest::randomForest(X, y, ntree = 10)
#'   m <- export_random_forest(rf, "hrd")
#'   all.equal(predict_jumble_model(m, X[1:3, ]), unname(predict(rf, X[1:3, ])))
#' }
#' @export
export_random_forest <- function(rf, slot, positive = NULL, provenance = list(), output = NULL) {
  if (!inherits(rf, "randomForest")) stop("rf must be a fitted randomForest object", call. = FALSE)
  if (!requireNamespace("randomForest", quietly = TRUE)) {
    stop("package 'randomForest' is needed to read the fitted forest (at export time only)", call. = FALSE)
  }
  if (is.null(rf$forest)) stop("the forest was not kept (keep.forest = FALSE)", call. = FALSE)
  ncat <- rf$forest$ncat
  if (any(ncat != 1)) stop("categorical predictors are not supported; numeric features only", call. = FALSE)
  features <- names(rf$forest$xlevels)
  if (is.null(features)) features <- names(ncat)
  if (is.null(features)) features <- rownames(rf$importance)
  if (is.null(features)) stop("cannot recover the predictor names from the forest", call. = FALSE)
  type <- rf$type
  if (!type %in% c("regression", "classification")) stop("unsupported forest type '", type, "'", call. = FALSE)
  trees <- lapply(seq_len(rf$ntree), function(k) {
    tr <- randomForest::getTree(rf, k = k, labelVar = FALSE)
    leaf <- tr[, "status"] == -1
    list(
      left = as.integer(tr[, "left daughter"]),
      right = as.integer(tr[, "right daughter"]),
      split_var = as.integer(ifelse(leaf, 0L, tr[, "split var"])),
      split_point = ifelse(leaf, NA_real_, as.numeric(tr[, "split point"])),
      prediction = ifelse(leaf, as.numeric(tr[, "prediction"]), NA_real_)
    )
  })
  payload <- list(type = type, trees = trees)
  if (type == "classification") {
    classes <- as.character(rf$classes)
    if (is.null(positive)) positive <- classes[length(classes)]
    if (!positive %in% classes) stop("positive class '", positive, "' is not among ", paste(classes, collapse = ", "), call. = FALSE)
    payload$classes <- classes
    payload$positive <- positive
  }
  provenance <- c(list(exported_from = paste0("randomForest ", as.character(utils::packageVersion("randomForest"))),
                       ntree = rf$ntree, mtry = rf$mtry), provenance)
  new_jumble_model(slot, "forest", features, payload, provenance, output)
}

#' Load a model file given to run_jumble
#'
#' A `jumble_model` file is validated and its slot checked; a plain function is accepted; any other object only where
#' `legacy_ok` (the HRD hook, which evaluates fitted objects through `predict()`).
#' @noRd
load_model_file <- function(path, what, slots, legacy_ok) {
  if (is.null(path)) return(NULL)
  if (!is.character(path) || length(path) != 1 || !file.exists(path)) {
    warning("Provided ", what, " does not exist. Ignoring it.")
    return(NULL)
  }
  obj <- readRDS(path)
  if (inherits(obj, "jumble_model")) {
    validate_jumble_model(obj)
    if (!obj$slot %in% slots) {
      stop(what, " holds a model for slot '", obj$slot, "'; expected ", paste(slots, collapse = " or "), call. = FALSE)
    }
    return(obj)
  }
  if (is.function(obj) || isTRUE(legacy_ok)) return(obj)
  stop(what, " must hold a jumble_model (see ?read_jumble_model) or a function of the feature table", call. = FALSE)
}

#' Write and read a model container as JSON
#'
#' A linear or logistic container written as plain JSON.
#' The file carries the fields of the container (coefficients at 15 significant digits, or at 17 where 15 would not
#' read back as the same numbers) and the digest computed over them. Reading takes every field from the file and checks
#' it as \code{\link{validate_jumble_model}} does: a file without its container version, feature-set version or output
#' kind is refused, as is one whose versions this package does not provide, or whose recorded digest differs from the
#' digest over its defining fields (every field but \code{provenance} and \code{written_by}), so an edited
#' coefficient, version or output kind is caught. The bundled JumbleHRD model ships as
#' \code{inst/extdata/jumble_hrd_model.json}. Forest models, and models whose payload holds more than the coefficients
#' or a coefficient that is not finite, are written with \code{\link{write_jumble_model}} only.
#'
#' @param model A \code{jumble_model} of class \code{"linear"} or \code{"logistic"}.
#' @param path File path.
#' @return \code{write_jumble_model_json()} returns the path invisibly; \code{read_jumble_model_json()} the
#'   validated model.
#' @examples
#' f <- tempfile(fileext = ".json")
#' write_jumble_model_json(jumble_hrd_model(), f)
#' identical(read_jumble_model_json(f)$digest, jumble_hrd_model()$digest)
#' @export
write_jumble_model_json <- function(model, path) {
  validate_jumble_model(model)
  if (!model$class %in% c("linear", "logistic")) {
    stop("JSON export is for linear and logistic models; use write_jumble_model()", call. = FALSE)
  }
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("Package 'jsonlite' is required to write a model as JSON.", call. = FALSE)
  }
  extra <- setdiff(names(model$payload), "coefficients")
  if (length(extra)) {
    stop("the JSON file carries the coefficients only; this model's payload also holds ", paste(extra, collapse = ", "),
         "; use write_jumble_model()", call. = FALSE)
  }
  if (!all(is.finite(model$payload$coefficients))) {
    stop("JSON cannot carry a coefficient that is not finite; use write_jumble_model()", call. = FALSE)
  }
  body <- list(
    container_version = model$container_version,
    slot = model$slot,
    class = model$class,
    features = model$features,
    feature_set_version = model$feature_set_version,
    output = model$output,
    provenance = model$provenance,
    payload = list(coefficients = as.list(model$payload$coefficients)),
    digest = model$digest,
    written_by = paste("JumbleCNV", as.character(utils::packageVersion("JumbleCNV")))
  )
  to_json <- function(digits) jsonlite::toJSON(body, auto_unbox = TRUE, digits = digits, pretty = TRUE, null = "null")
  read_back <- function(json) {
    tryCatch(model_from_json(jsonlite::fromJSON(json, simplifyVector = TRUE), path), error = function(e) NULL)
  }
  # coefficients at 15 significant digits where they read back as the same numbers, else at 17
  json <- to_json(NA)
  if (!identical(read_back(json)$payload$coefficients, model$payload$coefficients)) json <- to_json(I(17))
  if (is.null(read_back(json))) {
    stop("the model does not read back from JSON as the same model; rebuild it with new_jumble_model(), which stores ",
         "the coefficients as doubles without a negative zero", call. = FALSE)
  }
  writeLines(json, path)
  invisible(path)
}

#' @rdname write_jumble_model_json
#' @export
read_jumble_model_json <- function(path) {
  if (!is.character(path) || length(path) != 1 || !file.exists(path)) stop("model file not found: ", path, call. = FALSE)
  if (!requireNamespace("jsonlite", quietly = TRUE)) {
    stop("Package 'jsonlite' is required to read a model from JSON.", call. = FALSE)
  }
  model_from_json(jsonlite::fromJSON(path, simplifyVector = TRUE), path)
}

#' A model container from the fields of a parsed JSON file, each taken as the file states it, then validated
#' @noRd
model_from_json <- function(j, path) {
  if (!is.list(j) || !all(c("features", "payload") %in% names(j)) || !is.list(j[["payload"]]) ||
      !"coefficients" %in% names(j[["payload"]])) {
    stop("not a jumble_model JSON file: ", path, call. = FALSE)
  }
  strings <- c("container_version", "slot", "class", "feature_set_version", "output", "digest")
  bad <- strings[!vapply(strings, function(k) k %in% names(j) && is.character(j[[k]]) && length(j[[k]]) == 1,
                         logical(1))]
  if (length(bad)) stop("model file ", path, " lacks ", paste(bad, collapse = ", "), " as a single string", call. = FALSE)
  coefficients <- unlist(j[["payload"]][["coefficients"]])
  if (is.numeric(coefficients)) coefficients <- coefficients + 0   # JSON reads whole numbers back as integers
  model <- structure(list(
    container_version = j[["container_version"]], slot = j[["slot"]], class = j[["class"]],
    features = as.character(j[["features"]]), feature_set_version = j[["feature_set_version"]],
    output = j[["output"]], provenance = if (is.null(j[["provenance"]])) list() else j[["provenance"]],
    payload = list(coefficients = coefficients), digest = j[["digest"]]
  ), class = "jumble_model")
  validate_jumble_model(model)
}
