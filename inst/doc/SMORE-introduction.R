## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.width = 6,
  fig.height = 4
)
library(SMORE)

## ----example-data-------------------------------------------------------------
set.seed(123)

W <- matrix(
  runif(20 * 8),
  nrow = 20,
  ncol = 8
)

dim(W)

## ----fit-model----------------------------------------------------------------
fit <- fit_smore(
  W = W,
  q = 2,
  n_iter = 30,
  n_burn = 10,
  K_init = 2,
  K_plus_max = 4,
  K_sum_max = 20,
  nu0_add = 2,
  S0_scale_mult = 1,
  loglik_every = 1,
  compute_dahl = TRUE,
  seed = 123
)

## ----dahl-summary-------------------------------------------------------------
fit$dahl_cluster
table(fit$dahl_cluster)
fit$K_plus_prob
fit$dahl_iteration

## ----posterior-similarity-----------------------------------------------------
fit$psm

## ----output-names-------------------------------------------------------------
names(fit)

## ----loading-dim--------------------------------------------------------------
dim(fit$B)

## ----eta-dim------------------------------------------------------------------
dim(fit$eta)

## ----clusters-----------------------------------------------------------------
fit$xi
table(fit$xi)

## ----nclusters----------------------------------------------------------------
fit$K_plus

## ----cluster-trace------------------------------------------------------------
table(fit$K_plus_trace[seq_len(fit$n_save)])

## ----s0-----------------------------------------------------------------------
fit$S0           # fixed full prior scale matrix
fit$dahl_cluster
fit$psm

## ----occupied-count-trace-----------------------------------------------------
plot(fit$post_burn_iteration, fit$K_plus_trace, type = "l",
     xlab = "Iteration", ylab = "Occupied clusters")

## ----available-methods--------------------------------------------------------
available_benchmark_methods()

## ----benchmark-data-----------------------------------------------------------
set.seed(123)

n <- 30
p <- 20
true_label <- rep(1:3, each = 10)

X <- matrix(
  rnorm(n * p),
  nrow = n,
  ncol = p
)

X[true_label == 2, 1:5] <- X[true_label == 2, 1:5] + 2
X[true_label == 3, 1:5] <- X[true_label == 3, 1:5] - 2

## ----labelled-benchmark-------------------------------------------------------
bench <- benchmark_with_labels(
  data_mat = X,
  true_label = true_label,
  dimension_methods = "PCA",
  clustering_methods = "Kmeans",
  kdim = 2,
  cluster_count = 3,
  features_in_rows = FALSE
)

bench

## ----benchmark-clusters-------------------------------------------------------
bench$cluster_assignment[[1]]

## ----unlabelled-benchmark-----------------------------------------------------
bench_unlabelled <- benchmark_without_labels(
  data_mat = X,
  cluster_count = 3,
  dimension_methods = "PCA",
  clustering_methods = "Kmeans",
  kdim = 2,
  features_in_rows = FALSE
)

bench_unlabelled

