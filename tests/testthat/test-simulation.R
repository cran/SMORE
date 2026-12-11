test_that("profile simulation returns requested sizes and levels", {
  set.seed(1)
  result <- simulate_beta_methylation(
    100, 0.4, 0.3, 0.2, 0.1,
    params_u = c(a = 0.05, b = 0.02),
    params_dense = c(a = 5.8, b = 4.9), levels = 5
  )
  expect_length(result$continuous, 100)
  expect_length(result$ordinal, 100)
  expect_true(all(result$continuous >= 0 & result$continuous <= 1))
  expect_true(all(result$ordinal %in% 1:5))
})

test_that("mean imputation removes missing values", {
  x <- matrix(c(1, NA, 3, 2, 4, NA), nrow = 3)
  expect_false(anyNA(mean_impute(x)))
})
