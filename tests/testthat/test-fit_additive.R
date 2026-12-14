test_that("fit_additive works", {
  n <- 1000
  reg_fun  <- vector(mode = 'list', length = 2)
  reg_fun[[1]] <- function(x) (x^3)/3
  reg_fun[[2]] <- function(x) x
  X <- matrix(rnorm(n * 2 ), n, 2)
  f_true <- function(x) reg_fun[[1]](x[, 1]) + reg_fun[[2]](x[, 2])
  Y <- f_true(X) + rnorm(n)
  f_hat <- fit_additive(X=X, Y=Y, method = "llf_progression")
  expect_s3_class(f_hat,'custom_model')
})
