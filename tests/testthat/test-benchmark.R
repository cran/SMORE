test_that("benchmark methods are available", {

  methods <- available_benchmark_methods()

  expect_type(methods, "list")
  expect_true("dimension_reduction" %in% names(methods))
  expect_true("clustering" %in% names(methods))

  expect_true("PCA" %in% methods$dimension_reduction)
  expect_true("Kmeans" %in% methods$clustering)
})


test_that("PCA and Kmeans benchmark runs successfully", {

  skip_if_not_installed("tibble")
  skip_if_not_installed("R.utils")
  skip_if_not_installed("mclust")
  skip_if_not_installed("aricode")
  skip_if_not_installed("clue")

  set.seed(123)

  dat <- simulate_clustered_beta_data(
    n = 30,
    p = 20,
    k = 3,
    preprocess = FALSE
  )

  result <- benchmark_with_labels(
    data_mat = dat$mat,
    true_label = dat$raw$cluster,
    dimension_methods = "PCA",
    clustering_methods = "Kmeans",
    kdim = 2,
    cluster_count = 3,
    features_in_rows = FALSE
  )

  expect_s3_class(result, "data.frame")
  expect_equal(nrow(result), 1L)

  expect_equal(result$dim_red, "PCA")
  expect_equal(result$clustering, "Kmeans")
  expect_equal(result$method_pair, "PCA + Kmeans")

  expect_true(is.finite(result$ARI))
  expect_true(is.finite(result$NMI))
  expect_true(is.finite(result$AMI))
  expect_true(is.finite(result$FMI))

  expect_true(result$ARI >= -1 && result$ARI <= 1)
  expect_true(result$NMI >= 0 && result$NMI <= 1)
  expect_true(result$FMI >= 0 && result$FMI <= 1)

  expect_length(result$cluster_assignment[[1]], 30L)

  expect_true(is.finite(result$time_total))
  expect_true(result$time_total >= 0)
})
