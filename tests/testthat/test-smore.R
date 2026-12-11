test_that("SMORE model runs successfully", {

  set.seed(123)

  # 20 CpG sites x 8 cells
  W <- matrix(
    runif(20 * 8),
    nrow = 20,
    ncol = 8
  )

  fit <- fit_smore(
    W = W,
    q = 2,
    n_iter = 30,
    n_burn = 10,
    K_init = 2,
    K_plus_max = 4,
    K_sum_max = 20,
    loglik_every = 1
  )

  expect_type(fit, "list")

  expected_names <- c(
    "B",
    "eta",
    "gamma",
    "xi",
    "K_plus",
    "mu_trace",
    "variance_trace",
    "K_plus_trace",
    "loglik_trace",
    "xi_trace",
    "log_Vn",
    "log_Vn_ratio",
    "S0",
    "n_save"
  )

  expect_true(all(expected_names %in% names(fit)))

  expect_equal(dim(fit$B), c(20L, 2L))
  expect_equal(dim(fit$eta), c(2L, 8L))

  expect_length(fit$xi, 8L)

  expect_true(all(is.finite(fit$B)))
  expect_true(all(is.finite(fit$eta)))
  expect_true(all(fit$xi >= 1))

  expect_true(fit$K_plus >= 1)
  expect_true(fit$n_save > 0)
})


test_that("SMORE ordinal conversion works correctly", {

  W <- matrix(
    c(
      0.10,
      0.30,
      0.50,
      0.70,
      0.90
    ),
    nrow = 5
  )

  Y <- SMORE:::to_ordinal(W)

  expect_equal(
    as.integer(Y),
    1:5
  )

  expect_equal(
    dim(Y),
    dim(W)
  )
})
