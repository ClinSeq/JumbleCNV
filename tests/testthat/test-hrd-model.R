library(testthat)
library(JumbleCNV)

# JumbleHRD (R/hrd_model.R): the bundled logistic model and its score table. The expected values here are computed
# from the published coefficients by hand, so a change to a coefficient or to the feature definition fails the test.

variability_fixture <- function(gain = 120, loss = 90, focal_gain = 20, focal_loss = 15) {
  data.table::data.table(var_gain = gain, var_loss = loss, var_focal_gain = focal_gain, var_focal_loss = focal_loss,
                         n_bins = 500L, bin_mb = 5, trend_mb = 25)
}

# The model's own arithmetic, written out independently of the package's prediction path.
expected_score <- function(v, fraction, cancer_type) {
  b <- c("(Intercept)" = -34.7164018327, z_var_gain = 3.24549315074, z_var_loss = 3.99072066802,
         z_var_focal_gain = -1.58750239051, z_var_focal_loss = 0.307622393185,
         type_Ovary = 1.85726212927, type_Pancreas = 1.88503438382, type_Prostate = -0.809830471546)
  lt <- log(fraction)
  eta <- b[["(Intercept)"]] +
    b[["z_var_gain"]] * (log1p(v$var_gain) - lt) + b[["z_var_loss"]] * (log1p(v$var_loss) - lt) +
    b[["z_var_focal_gain"]] * (log1p(v$var_focal_gain) - lt) +
    b[["z_var_focal_loss"]] * (log1p(v$var_focal_loss) - lt)
  if (cancer_type != "Breast") eta <- eta + b[[paste0("type_", cancer_type)]]
  1 / (1 + exp(-eta))
}

test_that("the bundled model is a valid container for the hrd slot", {
  m <- jumble_hrd_model()
  expect_s3_class(m, "jumble_model")
  expect_silent(validate_jumble_model(m))
  expect_identical(m$slot, "hrd")
  expect_identical(m$class, "logistic")
  expect_identical(m$feature_set_version, jumble_model_slots()$hrd$feature_set_version)
  expect_true(all(m$features %in% jumble_model_slots()$hrd$features))
  expect_identical(m$provenance$name, "JumbleHRD")
})

test_that("the hrd slot carries feature set 5: the areas per unit fraction, and no fraction term", {
  spec <- jumble_model_slots()$hrd
  expect_identical(spec$feature_set_version, "5")
  expect_identical(spec$features, c("z_var_gain", "z_var_loss", "z_var_focal_gain", "z_var_focal_loss",
                                    "type_Ovary", "type_Pancreas", "type_Prostate"))
  expect_false(any(c("local_gain", "local_loss", "focal_gain", "log_tdf") %in% spec$features))
})

test_that("a change of tumour content cancels: the constraint holds by construction", {
  # the same tumour at half the content has half the areas; its score must not move
  base <- variability_fixture()
  s1 <- compute_jumble_hrd(base, fractions = 0.6)$Ovary
  half <- data.table::data.table(var_gain = 60, var_loss = 45, var_focal_gain = 10, var_focal_loss = 7.5)
  s2 <- compute_jumble_hrd(half, fractions = 0.3)$Ovary
  expect_equal(s1, s2, tolerance = 0.02)
  # the sum of the area coefficients is what the fraction term used to cancel; there is no fraction term now
  expect_false("log_tdf" %in% names(JumbleCNV:::JUMBLE_HRD_COEFFICIENTS))
})

test_that("a model built for an earlier feature set, or on a removed feature, is refused", {
  old <- structure(list(container_version = "1", slot = "hrd", class = "linear",
                        features = c("local_gain", "local_loss", "focal_gain"), feature_set_version = "2",
                        output = "score", provenance = list(), digest = "x",
                        payload = list(coefficients = c("(Intercept)" = 0, local_gain = 1, local_loss = 1, focal_gain = 1))),
                   class = "jumble_model")
  expect_error(validate_jumble_model(old), "feature set version 2")
  expect_error(new_jumble_model("hrd", "linear", "log_tdf",
                                list(coefficients = c("(Intercept)" = 0, log_tdf = 1))),
               "not provided by slot")
})

test_that("the score matches the coefficients, for every cancer type", {
  v <- variability_fixture()
  tab <- compute_jumble_hrd(v, fractions = c(0.2, 0.5, 0.9))
  for (ct in jumble_hrd_cancer_types()) {
    for (i in seq_len(nrow(tab))) {
      expect_equal(tab[[ct]][i], expected_score(v, tab$fraction[i], ct), tolerance = 1e-10,
                   info = paste(ct, tab$fraction[i]))
    }
  }
})

test_that("the table has one row per fraction and one column per cancer type", {
  tab <- compute_jumble_hrd(variability_fixture())
  expect_identical(names(tab), c("fraction", jumble_hrd_cancer_types(), "calibrated"))
  expect_identical(nrow(tab), 100L)
  expect_equal(tab$fraction, seq(0.01, 1.00, by = 0.01))
  expect_true(all(vapply(jumble_hrd_cancer_types(),
                         function(ct) all(tab[[ct]] >= 0 & tab[[ct]] <= 1, na.rm = TRUE), logical(1))))
})

test_that("below the fraction floor no score is given, and below the calibration floor it is marked", {
  v <- variability_fixture()
  tab <- compute_jumble_hrd(v, fractions = c(0.01, 0.04, 0.05, 0.08, 0.10, 0.30))
  expect_true(all(is.na(tab$Ovary[tab$fraction < 0.05])))      # not computed, rather than computed wrongly
  expect_false(any(is.na(tab$Ovary[tab$fraction >= 0.05])))
  expect_identical(tab$calibrated, tab$fraction >= 0.10)
  expect_true(all(c("calibrated") %in% names(tab)))
})

test_that("the type terms shift the score as the coefficients say", {
  v <- variability_fixture()
  tab <- compute_jumble_hrd(v, fractions = 0.5)
  logit <- function(p) log(p / (1 - p))
  expect_equal(logit(tab$Ovary) - logit(tab$Breast), 1.85726212927, tolerance = 1e-6)
  expect_equal(logit(tab$Pancreas) - logit(tab$Breast), 1.88503438382, tolerance = 1e-6)
  expect_equal(logit(tab$Prostate) - logit(tab$Breast), -0.809830471546, tolerance = 1e-6)
})

test_that("the score rises with within-arm loss and falls with the fraction", {
  low <- compute_jumble_hrd(variability_fixture(loss = 40), fractions = 0.5)$Ovary
  high <- compute_jumble_hrd(variability_fixture(loss = 140), fractions = 0.5)$Ovary
  expect_gt(high, low)
  sweep <- compute_jumble_hrd(variability_fixture(), fractions = c(0.2, 0.4, 0.8))$Ovary
  expect_true(all(diff(sweep) < 0))
})

test_that("a variability table without the four areas is refused", {
  expect_error(compute_jumble_hrd(data.table::data.table(var_gain = 1)), "var_loss")
})

test_that("an unknown cancer type is refused", {
  expect_error(JumbleCNV:::jumble_hrd_features(variability_fixture(), 0.5, "Lung"))
})

test_that("a run writes the score table and no state", {
  td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
  if (td == "") td <- "inst/testdata/gene_panel"
  skip_if(!file.exists(file.path(td, "reference.RDS")), "Fixture not found")
  out <- tempfile(); dir.create(out)
  res <- suppressMessages(run_jumble(file.path(td, "samples", "test_sample_1.counts.RDS"),
                                     file.path(td, "reference.RDS"), output_dir = out, tumour_fraction = 0.4))
  p <- file.path(out, "test_sample_1.jumble_hrd.csv")
  expect_true(file.exists(p))
  tab <- data.table::fread(p)
  expect_identical(names(tab), c("fraction", jumble_hrd_cancer_types(), "calibrated", "at_supplied_fraction"))
  expect_identical(sum(tab$at_supplied_fraction), 1L)
  expect_equal(tab$fraction[tab$at_supplied_fraction], 0.4)
  expect_equal(res$hrd$Ovary, tab$Ovary)
  v <- data.table::fread(file.path(out, "test_sample_1.cn_variability.csv"))
  expect_equal(tab$Ovary, compute_jumble_hrd(v)$Ovary)
  expect_false(file.exists(file.path(out, "test_sample_1.cn_features.csv")))
  expect_false(file.exists(file.path(out, "test_sample_1.custom_hrd.csv")))
})

test_that("a supplied model is applied to the same features and written beside JumbleHRD", {
  td <- system.file("testdata", "gene_panel", package = "JumbleCNV")
  if (td == "") td <- "inst/testdata/gene_panel"
  skip_if(!file.exists(file.path(td, "reference.RDS")), "Fixture not found")
  out <- tempfile(); dir.create(out)
  mf <- tempfile(fileext = ".RDS")
  write_jumble_model(export_linear_model(c("(Intercept)" = 0, z_var_loss = 1), "hrd"), mf)
  suppressMessages(run_jumble(file.path(td, "samples", "test_sample_1.counts.RDS"), file.path(td, "reference.RDS"),
                              output_dir = out, hrd_model_file = mf))
  p <- file.path(out, "test_sample_1.custom_hrd.csv")
  expect_true(file.exists(p))
  cu <- data.table::fread(p)
  expect_identical(names(cu), c("fraction", jumble_hrd_cancer_types(), "at_supplied_fraction"))
  v <- data.table::fread(file.path(out, "test_sample_1.cn_variability.csv"))
  # the model uses one feature and no type term, so every type column is the area per unit fraction at that row
  expect_equal(round(cu$Ovary, 8), round(log1p(v$var_loss) - log(cu$fraction), 8))
  expect_equal(cu$Ovary, cu$Prostate)
})

# The published form of the model: a JSON file that carries the coefficients exactly and the digest over them.
test_that("the bundled model round-trips through JSON with the same digest and coefficients", {
  skip_if_not_installed("jsonlite")
  f <- tempfile(fileext = ".json")
  write_jumble_model_json(jumble_hrd_model(), f)
  m <- read_jumble_model_json(f)
  expect_identical(m$digest, jumble_hrd_model()$digest)
  expect_identical(m$payload$coefficients, jumble_hrd_model()$payload$coefficients)
  expect_identical(m$features, jumble_hrd_model()$features)
})

test_that("the shipped JSON is the bundled model", {
  skip_if_not_installed("jsonlite")
  f <- system.file("extdata", "jumble_hrd_model.json", package = "JumbleCNV")
  expect_true(file.exists(f))
  expect_identical(read_jumble_model_json(f)$digest, jumble_hrd_model()$digest)
})

test_that("a JSON file with an edited coefficient is refused", {
  skip_if_not_installed("jsonlite")
  f <- tempfile(fileext = ".json")
  write_jumble_model_json(jumble_hrd_model(), f)
  txt <- readLines(f)
  i <- grep("\"z_var_loss\":", txt, fixed = TRUE)[1]   # the coefficient line, not the features array
  txt[i] <- sub("[0-9]\\.[0-9]+", "4.5", txt[i])
  writeLines(txt, f)
  expect_error(read_jumble_model_json(f), "digest mismatch")
})

test_that("a forest model is not written as JSON", {
  skip_if_not_installed("jsonlite")
  m <- jumble_hrd_model(); m$class <- "forest"
  expect_error(write_jumble_model_json(m, tempfile()), "linear and logistic|digest|payload")
})
