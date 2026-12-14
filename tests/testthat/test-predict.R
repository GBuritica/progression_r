test_that("predictions", {
  set.seed(123)
  n <- 1000
  p <- 2
  X <- matrix(rnorm(n * p), n, p)
  reg_fun <- function(x) x^3/3
  Y <- reg_fun(X[, 1])
  X_test <- matrix(rnorm(50 * p), 50, p)
  X_test[,1] <- seq(-2,2, length.out=50)
  ## fits
  llf_progression_forest <- llf_progression(X, Y)
  llf_predictions <- predict(llf_progression_forest, X_test)

  ## compares predictiosn
  res <- mean(Y < llf_predictions$predictions) < .55
  expect_equal(res, T)
})

test_that("predictions", {
  set.seed(123)
  n <- 10000
  p <- 1
  X <- matrix(rnorm(n * p), n, p)
  reg_fun <- function(x) x^3/3
  Y <- reg_fun(X[, 1])
  X_test <- matrix(rnorm(100 * p), 100, p)
  X_test[,1] <- seq(-2,2, length.out=100)
  ## fits
  llf_progression_forest <- llf_progression(X, Y)
  llf_predictions <- predict(llf_progression_forest, X_test)
  ## compares predictiosn
  res <- mean(Y < llf_predictions$predictions) < .55
  expect_equal(res, T)
})



