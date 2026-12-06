library(testthat)
library(JumbleCNV)

# Model container (R/model_container.R): learned models as data, predicted in base R. Exactness against randomForest::predict when
# that package is installed; hand-built trees pin the walk without it.

hrd_features <- jumble_model_slots()$hrd$features
# Three of the slot's features, used by the exporter tests as a small numeric feature set.
count_features <- c("z_var_gain", "z_var_loss", "z_var_focal_gain")

hand_regression_forest <- function() {
  # Tree 1 over z_var_focal_gain: <= 1 -> 10, else 20. Tree 2: z_var_loss <= 2 -> (z_var_focal_gain <= 0.5 -> 1, else 2), else 3.
  t1 <- list(left = c(2L, 0L, 0L), right = c(3L, 0L, 0L), split_var = c(1L, 0L, 0L),
             split_point = c(1, NA, NA), prediction = c(NA, 10, 20))
  t2 <- list(left = c(2L, 4L, 0L, 0L, 0L), right = c(3L, 5L, 0L, 0L, 0L), split_var = c(2L, 1L, 0L, 0L, 0L),
             split_point = c(2, 0.5, NA, NA, NA), prediction = c(NA, NA, 3, 1, 2))
  new_jumble_model("hrd", "forest", c("z_var_focal_gain", "z_var_loss"), list(type = "regression", trees = list(t1, t2)))
}

hand_classification_forest <- function() {
  trees <- lapply(1:3, function(k) list(left = c(2L, 0L, 0L), right = c(3L, 0L, 0L), split_var = c(1L, 0L, 0L),
                                         split_point = c(k, NA, NA), prediction = c(NA, 1, 2)))
  new_jumble_model("hrd", "forest", "z_var_loss",
                   list(type = "classification", trees = trees, classes = c("neg", "pos"), positive = "pos"))
}

test_that("linear and logistic containers predict intercept plus weighted features", {
  m <- new_jumble_model("hrd", "linear", c("z_var_focal_gain", "z_var_loss"),
                        list(coefficients = c("(Intercept)" = 1, z_var_focal_gain = 2, z_var_loss = -1)))
  nd <- data.frame(z_var_focal_gain = c(0, 3, -1), z_var_loss = c(0, 1, 4))
  expect_equal(predict_jumble_model(m, nd), 1 + 2 * nd$z_var_focal_gain - nd$z_var_loss)
  ml <- new_jumble_model("hrd", "logistic", c("z_var_focal_gain", "z_var_loss"),
                         list(coefficients = c("(Intercept)" = 1, z_var_focal_gain = 2, z_var_loss = -1)))
  expect_equal(predict_jumble_model(ml, nd), stats::plogis(1 + 2 * nd$z_var_focal_gain - nd$z_var_loss))
  expect_identical(m$class, "linear")
  expect_identical(m$feature_set_version, jumble_model_slots()$hrd$feature_set_version)
})

test_that("a hand-built regression forest walks left on <= and averages leaves", {
  m <- hand_regression_forest()
  nd <- data.frame(z_var_focal_gain = c(0, 2, 1, 0.5), z_var_loss = c(1, 3, 2, 2))
  # row 1: 10 and 1; row 2: 20 and 3; row 3: z_var_focal_gain 1 <= 1 -> 10, z_var_loss 2 <= 2 and z_var_focal_gain 1 > 0.5 -> 2;
  # row 4: 10 and 1
  expect_equal(predict_jumble_model(m, nd), c(5.5, 11.5, 6, 5.5))
  expect_true(is.na(predict_jumble_model(m, data.frame(z_var_focal_gain = NA, z_var_loss = 1))))
})

test_that("a hand-built classification forest gives the positive vote fraction", {
  m <- hand_classification_forest()
  expect_equal(predict_jumble_model(m, data.frame(z_var_loss = c(0, 1.5, 2.5, 5))), c(0, 1 / 3, 2 / 3, 1))
})

test_that("containers are refused when they do not match what the package provides", {
  expect_error(new_jumble_model("nosuch", "linear", "z_var_loss", list(coefficients = c("(Intercept)" = 0, z_var_loss = 1))), "unknown slot")
  expect_error(new_jumble_model("hrd", "linear", "not_a_feature", list(coefficients = c("(Intercept)" = 0, not_a_feature = 1))),
               "not provided by slot")
  expect_error(new_jumble_model("hrd", "linear", "z_var_loss", list(coefficients = c("(Intercept)" = 0))), "one per feature")
  expect_error(new_jumble_model("hrd", "spline", "z_var_loss", list()), "unknown model class")
  for (cl in list(c("linear", "logistic"), NULL)) {
    expect_error(new_jumble_model("hrd", cl, "z_var_loss", list(coefficients = c("(Intercept)" = 0, z_var_loss = 1))),
                 "unknown model class")
  }
  m <- new_jumble_model("hrd", "linear", "z_var_loss", list(coefficients = c("(Intercept)" = 0, z_var_loss = 1)))
  stale <- m; stale$feature_set_version <- "0"
  expect_error(validate_jumble_model(stale), "feature set version")
  tampered <- m; tampered$payload$coefficients[["z_var_loss"]] <- 2
  expect_error(validate_jumble_model(tampered), "digest mismatch")
  # a tree whose child does not exceed its parent would loop; refused
  cyc <- list(left = c(1L, 0L), right = c(2L, 0L), split_var = c(1L, 0L), split_point = c(1, NA), prediction = c(NA, 1))
  expect_error(new_jumble_model("hrd", "forest", "z_var_loss", list(type = "regression", trees = list(cyc))), "child indices")
  bad_leaf <- list(left = c(2L, 0L, 0L), right = c(3L, 0L, 0L), split_var = c(1L, 0L, 0L), split_point = c(1, NA, NA),
                   prediction = c(NA, 1, 7))
  expect_error(new_jumble_model("hrd", "forest", "z_var_loss", list(type = "classification", trees = list(bad_leaf),
                                                             classes = c("a", "b"), positive = "b")), "class indices")
  expect_error(predict_jumble_model(m, data.frame(z_var_focal_gain = 1)), "lacks feature")
})

test_that("write and read round-trip a container unchanged", {
  m <- hand_regression_forest()
  f <- tempfile(fileext = ".RDS")
  write_jumble_model(m, f)
  r <- read_jumble_model(f)
  expect_identical(r, m)
  expect_output(print(r), "jumble_model: slot 'hrd'")
  expect_error(read_jumble_model(tempfile()), "not found")
  saveRDS(list(a = 1), f)
  expect_error(read_jumble_model(f), "not a jumble_model")
})

test_that("the hrd slot carries the variability features", {
  expect_true(all(count_features %in% hrd_features))
  expect_true(all(c("z_var_gain", "z_var_loss", "z_var_focal_gain", "z_var_focal_loss",
                    "type_Ovary", "type_Pancreas", "type_Prostate") %in% hrd_features))
  expect_false("log_tdf" %in% hrd_features)          # the fraction is inside each z, not a term of its own
  expect_false(any(c("gis", "GIS") %in% names(jumble_model_slots())))
  expect_false(exists("gis_model", envir = asNamespace("JumbleCNV"), inherits = FALSE))
  expect_error(new_jumble_model("hrd", "linear", "loh", list(coefficients = c("(Intercept)" = 0, loh = 1))),
               "not provided by slot")
})

test_that("an exported regression randomForest predicts exactly as randomForest does", {
  skip_if_not_installed("randomForest")
  set.seed(11)
  X <- as.data.frame(matrix(runif(3 * 300), ncol = 3, dimnames = list(NULL, count_features)))
  y <- 3 + 2 * X$z_var_loss - X$z_var_focal_gain + 0.5 * X$z_var_gain + rnorm(300, sd = 0.2)
  rf <- randomForest::randomForest(X, y, ntree = 25)
  m <- export_random_forest(rf, "hrd", provenance = list(note = "test fit on random features"))
  Xn <- as.data.frame(matrix(runif(3 * 40), ncol = 3, dimnames = list(NULL, count_features)))
  expect_equal(predict_jumble_model(m, Xn), unname(predict(rf, Xn)), tolerance = 1e-12)
  expect_identical(m$payload$type, "regression")
  expect_length(m$payload$trees, 25)
  expect_error(export_random_forest(list(), "hrd"), "fitted randomForest")
})

test_that("an exported classification randomForest gives the positive vote fraction exactly", {
  skip_if_not_installed("randomForest")
  set.seed(12)
  X <- as.data.frame(matrix(runif(3 * 300), ncol = 3, dimnames = list(NULL, count_features)))
  y <- factor(ifelse(X$z_var_loss + X$z_var_gain > 1 + rnorm(300, sd = 0.2), "HRD", "noHRD"), levels = c("noHRD", "HRD"))
  rf <- randomForest::randomForest(X, y, ntree = 25)
  m <- export_random_forest(rf, "hrd", positive = "HRD")
  Xn <- as.data.frame(matrix(runif(3 * 40), ncol = 3, dimnames = list(NULL, count_features)))
  expect_equal(predict_jumble_model(m, Xn), unname(predict(rf, Xn, type = "prob")[, "HRD"]), tolerance = 1e-12)
  expect_error(export_random_forest(rf, "hrd", positive = "nosuch"), "not among")
})

test_that("the HRD hook accepts containers and reports the model's own score", {
  feats <- as.data.frame(as.list(setNames(rep(1, 3), count_features)))
  feats$z_var_focal_gain <- 2; feats$z_var_loss <- 3
  expect_equal(apply_hrd_model(hand_regression_forest(), feats), (20 + 3) / 2)
  # a classification model's score is its probability, between 0 and 1
  expect_equal(apply_hrd_model(hand_classification_forest(), feats), 2 / 3)
  other <- hand_regression_forest(); other$slot <- "other"
  expect_error(apply_hrd_model(other, feats), "expected 'hrd'")
})

test_that("the digest is the same on every R version: a fixed model has a fixed digest", {
  m <- new_jumble_model("hrd", "linear", c("z_var_focal_gain", "z_var_loss"),
                        list(coefficients = c("(Intercept)" = 1, z_var_focal_gain = -0.5, z_var_loss = 2)))
  expect_identical(m$digest, "879cb42ff40f7ee8b4be73dae7057a01")
})

test_that("a whole-number coefficient gives the same model and digest stored as integer or double", {
  int <- export_linear_model(c("(Intercept)" = 1L, z_var_loss = 2L), "hrd")
  dbl <- export_linear_model(c("(Intercept)" = 1, z_var_loss = 2), "hrd")
  expect_identical(int$digest, dbl$digest)
  expect_identical(int$payload$coefficients, dbl$payload$coefficients)
})
