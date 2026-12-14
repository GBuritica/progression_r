test_that("matrix multiplication works", {
   mat <- matrix(c(1,3,2,4), nrow = 2)
   vect <- c(1,1)
   res<-times(mat,vect)
   expect_equal(res, c(3,7))
})
