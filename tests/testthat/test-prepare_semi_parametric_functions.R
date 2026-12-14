test_that("semi-parametric preparation works", {
  set.seed(123)
  data <- rnorm(500)
  functions <- prepare_semi_parametric_functions(data, fast=F)
  p <- functions$cdf(data)
  q <- functions$inverse_cdf(p)
  bool <- unname(abs(data-q) < .2) ## error admitted for function approximations
  expect_equal(
    all(bool)
    , TRUE)
})

test_that("semi-parametric preparation works", {
  set.seed(123)
  data <- rnorm(500)
  functions <- prepare_semi_parametric_functions(data, fast=T)
  p <- functions$cdf(data)
  q <- functions$inverse_cdf(p)
  bool <- unname(abs(data-q) < .2) ## error admitted for function approximations
  expect_equal(
    all(bool)
    , TRUE)
})


