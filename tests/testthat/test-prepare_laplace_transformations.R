test_that("data to Laplace and Laplace to data is bijection", {
  set.seed(123)
  data <- rnorm(1000)
  transformations <- prepare_laplace_transformations(data)
  laplace_values <- transformations$data_to_laplace(data)
  reconstructed_data <- transformations$laplace_to_data(laplace_values)

  expect_equal(
    data
    , reconstructed_data)
})

