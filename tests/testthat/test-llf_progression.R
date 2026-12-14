test_that("llf_progression", {
  set.seed(123)
  n <- 100
  p <- 2
  X <- matrix(rnorm(n * p), n, p)
  Y <- X[, 1] + rnorm(n)
  expect_warning(llf_progression_forest <- llf_progression(X, Y))
  expect_s3_class(llf_progression_forest, 'llf_progression')
})


test_that("llf_progression", {
  set.seed(123)
  n <- 100
  p <- 1
  X <- matrix(rnorm(n * p), n, p)
  Y <- X[, 1] + rnorm(n)
  llf_progression_forest <- llf_progression(as.matrix(X), Y, both.sided = FALSE)
  expect_s3_class(llf_progression_forest, 'llf_progression')
})
