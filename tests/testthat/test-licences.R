library(testthat)
library(JumbleCNV)

# Licence guard (the package is Apache-2.0): no package under a GPL or LGPL licence may enter Depends,
# Imports or LinkingTo. Suggests is free (bamsignals and DNAcopy stay there for the black-box agreement tests, and
# randomForest for exporting a supplied forest model). Base R packages are exempt: they are part of R itself.

test_that("no GPL or LGPL package in Depends, Imports or LinkingTo", {
  desc_file <- system.file("DESCRIPTION", package = "JumbleCNV")
  if (desc_file == "" || !file.exists(desc_file)) desc_file <- "DESCRIPTION"
  skip_if(!file.exists(desc_file), "DESCRIPTION not found")
  desc <- read.dcf(desc_file)
  deps <- character(0)
  for (field in c("Depends", "Imports", "LinkingTo")) if (field %in% colnames(desc)) {
    v <- gsub("\\s*\\(.*?\\)", "", desc[1, field])
    deps <- c(deps, trimws(strsplit(v, ",")[[1]]))
  }
  deps <- setdiff(deps[nzchar(deps)], c("R", "methods", "stats", "utils", "grDevices", "graphics", "tools", "parallel"))
  offenders <- character(0)
  for (p in deps) {
    d <- tryCatch(utils::packageDescription(p), error = function(e) NULL, warning = function(w) NULL)
    if (is.null(d)) next
    if (identical(d$Priority, "base")) next
    if (grepl("GPL", d$License, ignore.case = FALSE)) offenders <- c(offenders, paste0(p, " (", d$License, ")"))
  }
  expect_length(offenders, 0)
  if (length(offenders)) message("GPL-licensed dependencies: ", paste(offenders, collapse = "; "))
})
