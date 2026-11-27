# The bundled JumbleHRD model as a JSON file, inst/extdata/jumble_hrd_model.json: the published form of the model a
# consumer pins by its digest (see ?write_jumble_model_json). Regenerated whenever R/hrd_model.R changes; the test
# "the shipped JSON is the bundled model" (tests/testthat/test-hrd-model.R) fails until it is.
# Usage (from the package root): Rscript data-raw/make_hrd_model_json.R
suppressMessages(pkgload::load_all(".", quiet = TRUE))
path <- file.path("inst", "extdata", "jumble_hrd_model.json")
write_jumble_model_json(jumble_hrd_model(), path)
cat("wrote", path, "digest", read_jumble_model_json(path)$digest, "\n")
