# Backbone weights (R/utils.R): X and Y bins never enter the backbone fit.

test_that("bins on X and Y have zero weight, also in a gene with more than 25 bins", {
  targets <- data.table::data.table(
    chromosome = c(rep("1", 40), rep("X", 30), rep("Y", 5)),
    gene = c(rep("GENEA", 30), rep("", 10), rep("GENEX", 30), rep("", 5)))
  w <- JumbleCNV:::compute_backbone_weights(targets)
  expect_equal(w[1:30], rep(25 / 30, 30))
  expect_equal(w[31:40], rep(1, 10))
  expect_equal(w[41:75], rep(0, 35))
})
