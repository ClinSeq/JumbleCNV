library(testthat)
library(JumbleCNV)

# JumbleHRD (R/hrd_model.R): the bundled logistic model and its score table. The expected values here are computed
# from the published coefficients by hand, so a change to a coefficient or to the feature definition fails the test.

variability_fixture <- function(gain = 120, loss = 90, focal_gain = 20, focal_loss = 15) {
  data.table::data.table(var_gain = gain, var_loss = loss, var_focal_gain = focal_gain, var_focal_loss = focal_loss,
                         n_bins = 500L)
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

test_that("halving the areas and the fraction together adds log((2 + area) / (1 + area)) to each area feature", {
  # an area feature is log1p(area) - log(fraction) = log((1 + area) / fraction); at half the area and half the
  # fraction it is log((2 + area) / fraction). Checked at areas of zero, where the term is log 2, at small areas and at
  # large ones; the logit changes by the sum of the four terms, each multiplied by its area's coefficient.
  areas <- c("var_gain", "var_loss", "var_focal_gain", "var_focal_loss")
  feats <- paste0("z_", areas)
  b <- JumbleCNV:::JUMBLE_HRD_COEFFICIENTS[feats]
  logit <- function(p) log(p / (1 - p))
  for (a in list(c(0, 0, 0, 0), c(2, 1, 0.5, 0.2), c(120, 90, 20, 15))) {
    full <- data.table::as.data.table(as.list(setNames(a, areas)))
    half <- data.table::as.data.table(as.list(setNames(a / 2, areas)))
    term <- setNames(log((2 + a) / (1 + a)), feats)
    f_full <- unlist(JumbleCNV:::jumble_hrd_features(full, 0.6, "Ovary")[feats])
    f_half <- unlist(JumbleCNV:::jumble_hrd_features(half, 0.3, "Ovary")[feats])
    expect_equal(f_half - f_full, term, tolerance = 1e-10, info = toString(a))
    s_full <- compute_jumble_hrd(full, fractions = 0.6)$Ovary
    s_half <- compute_jumble_hrd(half, fractions = 0.3)$Ovary
    expect_equal(logit(s_half) - logit(s_full), sum(b * term), tolerance = 1e-10, info = toString(a))
  }
  # the model has no separate fraction term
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

test_that("a last-bit difference in the coefficients keeps the model's digest", {
  m <- jumble_hrd_model()
  for (f in c(1 + .Machine$double.eps, 1 - .Machine$double.eps)) {
    shifted <- m
    shifted$payload$coefficients <- m$payload$coefficients * f
    expect_false(identical(shifted$payload$coefficients, m$payload$coefficients))
    expect_silent(validate_jumble_model(shifted))
  }
})

test_that("a coefficient with more than 15 significant digits is written to JSON exactly", {
  skip_if_not_installed("jsonlite")
  m <- export_linear_model(c("(Intercept)" = 1 / 3, z_var_loss = 0.1 + 0.2), "hrd")
  f <- tempfile(fileext = ".json")
  write_jumble_model_json(m, f)
  expect_identical(read_jumble_model_json(f)$payload$coefficients, m$payload$coefficients)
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

test_that("a JSON file is read with the versions and output it states, and refused without them", {
  skip_if_not_installed("jsonlite")
  src <- tempfile(fileext = ".json")
  write_jumble_model_json(jumble_hrd_model(), src)
  expect_identical(read_jumble_model_json(src), jumble_hrd_model())
  edited <- function(edit) {
    j <- jsonlite::fromJSON(src, simplifyVector = FALSE)
    j <- edit(j)
    f <- tempfile(fileext = ".json")
    writeLines(jsonlite::toJSON(j, auto_unbox = TRUE, digits = NA, pretty = TRUE, null = "null"), f)
    f
  }
  expect_error(read_jumble_model_json(edited(function(j) { j$feature_set_version <- "4"; j })), "feature set version 4")
  expect_error(read_jumble_model_json(edited(function(j) { j$container_version <- "2"; j })), "container version 2")
  expect_error(read_jumble_model_json(edited(function(j) { j$output <- "fraction"; j })), "digest mismatch")
  for (k in c("container_version", "feature_set_version", "output")) {
    expect_error(read_jumble_model_json(edited(function(j) { j[[k]] <- NULL; j })), paste("lacks", k), info = k)
  }
  expect_error(read_jumble_model_json(edited(function(j) { names(j)[names(j) == "features"] <- "features_x"; j })),
               "not a jumble_model JSON file")
})

test_that("models with whole-number, negative-zero or 17-digit coefficients round-trip through JSON", {
  skip_if_not_installed("jsonlite")
  round_trip <- function(m) {
    f <- tempfile(fileext = ".json")
    write_jumble_model_json(m, f)
    read_jumble_model_json(f)
  }
  for (m in list(export_linear_model(c("(Intercept)" = 1, z_var_loss = 2), "hrd"),
                 export_linear_model(c("(Intercept)" = -0, z_var_loss = 2), "hrd"),
                 export_linear_model(c("(Intercept)" = 0.1 + 0.2, z_var_loss = 1 / 3, z_var_gain = -2 / 7), "hrd",
                                     logistic = TRUE))) {
    back <- round_trip(m)
    expect_identical(back$digest, m$digest)
    expect_identical(back$payload$coefficients, m$payload$coefficients)
  }
  # a container whose coefficients were stored as integers or with a negative zero is refused at writing, not written
  # unreadable
  m <- export_linear_model(c("(Intercept)" = 1, z_var_loss = 2), "hrd")
  for (co in list(c("(Intercept)" = 1L, z_var_loss = 2L), c("(Intercept)" = -0, z_var_loss = 2))) {
    m$payload$coefficients <- co
    m$digest <- JumbleCNV:::model_digest(m)
    expect_error(write_jumble_model_json(m, tempfile(fileext = ".json")), "does not read back from JSON")
  }
  # what JSON cannot carry is named
  noted <- new_jumble_model("hrd", "linear", "z_var_loss", list(coefficients = c("(Intercept)" = 1, z_var_loss = 2),
                                                                note = "fitted with lm"))
  expect_error(write_jumble_model_json(noted, tempfile(fileext = ".json")), "payload also holds note")
  expect_error(write_jumble_model_json(export_linear_model(c("(Intercept)" = 1, z_var_loss = Inf), "hrd"),
                                       tempfile(fileext = ".json")), "not finite")
})

test_that("a forest model is not written as JSON", {
  skip_if_not_installed("jsonlite")
  m <- jumble_hrd_model(); m$class <- "forest"
  expect_error(write_jumble_model_json(m, tempfile()), "linear and logistic|digest|payload")
})

test_that("the fraction of 0.10 is calibrated and 0.05 is scored, also on a grid built with seq()", {
  v <- variability_fixture()
  for (fr in list(NULL, seq(0.01, 1.00, by = 0.01))) {
    tab <- if (is.null(fr)) compute_jumble_hrd(v) else compute_jumble_hrd(v, fractions = fr)
    expect_identical(tab$calibrated[9:11], c(FALSE, TRUE, TRUE))
    expect_identical(is.na(tab$Ovary[4:5]), c(TRUE, FALSE))
  }
  expect_identical(compute_jumble_hrd(v)$fraction[10], 0.1)
})

test_that("missing areas give no score at any fraction, also read back from CSV, and the sweep still plots", {
  na_v <- data.table::data.table(var_gain = NA_real_, var_loss = NA_real_, var_focal_gain = NA_real_,
                                 var_focal_loss = NA_real_, n_bins = 0L, n_arms = 0L, arms_measurable = 40L)
  types <- jumble_hrd_cancer_types()
  expect_true(all(is.na(unlist(compute_jumble_hrd(na_v, fractions = c(0.3, 0.9))[, types, with = FALSE]))))
  f <- tempfile(fileext = ".csv")
  data.table::fwrite(na_v, f)
  back <- data.table::fread(f)
  sc <- compute_jumble_hrd(back)
  expect_true(all(is.na(unlist(sc[, types, with = FALSE]))))
  g <- tempfile(fileext = ".csv")
  data.table::fwrite(sc, g)
  expect_s3_class(ggplot2::ggplot_build(plot_jumble_hrd(data.table::fread(g))), "ggplot_built")
  expect_false(anyNA(unlist(compute_jumble_hrd(variability_fixture(0, 0, 0, 0), fractions = c(0.3, 0.9))[, types, with = FALSE])))
})

test_that("a supplied model is not asked to score missing areas", {
  refuses_missing <- function(d) if (anyNA(d)) stop("missing values in newdata") else rep(0.5, nrow(d))
  na_v <- data.table::data.table(var_gain = NA_real_, var_loss = NA_real_, var_focal_gain = NA_real_, var_focal_loss = NA_real_)
  cu <- JumbleCNV:::compute_custom_hrd(na_v, refuses_missing, fractions = c(0.3, 0.9))
  expect_identical(names(cu), c("fraction", jumble_hrd_cancer_types()))
  expect_true(all(is.na(unlist(cu[, jumble_hrd_cancer_types(), with = FALSE]))))
  expect_identical(JumbleCNV:::compute_custom_hrd(variability_fixture(), refuses_missing, fractions = c(0.3, 0.9))$Ovary, c(0.5, 0.5))
  # a container that does not use the missing area gives no score either, in both tables
  part <- export_linear_model(c("(Intercept)" = 0.1, z_var_loss = 0.5), "hrd", logistic = TRUE)
  one_na <- data.table::data.table(var_gain = NA_real_, var_loss = 90, var_focal_gain = 20, var_focal_loss = 15)
  types <- jumble_hrd_cancer_types()
  expect_true(all(is.na(unlist(compute_jumble_hrd(one_na, c(0.3, 0.9), model = part)[, types, with = FALSE]))))
  expect_true(all(is.na(unlist(JumbleCNV:::compute_custom_hrd(one_na, part, c(0.3, 0.9))[, types, with = FALSE]))))
})
