#' Simulate one methylation profile
#'
#' @param n_features Number of features.
#' @param w_u,w_dense,w_inf1,w_inf0 Mixture weights. They must be non-negative
#'   and sum to one (within numerical tolerance).
#' @param params_u,params_dense Named beta parameters containing `a` and `b`.
#' @param levels Number of ordinal levels.
#' @return A list with continuous and ordinal vectors.
simulate_beta_methylation <- function(n_features, w_u, w_dense, w_inf1, w_inf0,
                                      params_u, params_dense, levels = 5L) {
  n_features <- .positive_integer(n_features, "n_features")
  levels <- .positive_integer(levels, "levels")
  weights <- c(w_u, w_dense, w_inf1, w_inf0)
  if (any(!is.finite(weights)) || any(weights < 0) || abs(sum(weights) - 1) > 1e-8) {
    stop("Mixture weights must be non-negative and sum to one.", call. = FALSE)
  }
  .validate_beta_params(params_u, "params_u")
  .validate_beta_params(params_dense, "params_dense")

  counts <- as.integer(stats::rmultinom(1L, n_features, weights))
  values <- c(
    stats::rbeta(counts[1L], params_u[["a"]], params_u[["b"]]),
    stats::rbeta(counts[2L], params_dense[["a"]], params_dense[["b"]]),
    rep.int(1, counts[3L]),
    rep.int(0, counts[4L])
  )
  ordinal <- as.integer(cut(values, breaks = seq(0, 1, length.out = levels + 1L),
                            include.lowest = TRUE, labels = FALSE))
  index <- sample.int(n_features)
  list(continuous = values[index], ordinal = ordinal[index])
}

#' Generate benchmark simulation replicates
#'
#' @param experiment_settings Named list of experiment configurations. Each
#'   configuration must contain `n_rows`, `cluster_configs`, `params_u`, and
#'   `params_dense`; it may contain `n_reps`, `seed` (or legacy `seeds`),
#'   `shuffle_idx`, and `levels`.
#' @return A named list containing continuous and ordinal replicate matrices.
generate_benchmark_experiments <- function(experiment_settings) {
  if (!is.list(experiment_settings) || is.null(names(experiment_settings))) {
    stop("experiment_settings must be a named list.", call. = FALSE)
  }
  out <- lapply(experiment_settings, function(config) {
    required <- c("n_rows", "cluster_configs", "params_u", "params_dense")
    missing <- setdiff(required, names(config))
    if (length(missing)) stop("Missing configuration fields: ", paste(missing, collapse = ", "), call. = FALSE)
    n_reps <- config$n_reps %||% 1L
    seed <- config$seed %||% config$seeds
    if (!is.null(seed)) set.seed(seed)
    total_cells <- sum(vapply(config$cluster_configs, function(x) x$n, numeric(1)))
    shuffle_idx <- config$shuffle_idx %||% seq_len(total_cells)
    if (!setequal(shuffle_idx, seq_len(total_cells))) {
      stop("shuffle_idx must be a permutation of all cell indices.", call. = FALSE)
    }
    continuous <- vector("list", n_reps)
    ordinal <- vector("list", n_reps)
    for (rep_i in seq_len(n_reps)) {
      cells <- unlist(lapply(config$cluster_configs, function(cluster) {
        lapply(seq_len(cluster$n), function(i) simulate_beta_methylation(
          n_features = config$n_rows,
          w_u = cluster$w_u, w_dense = cluster$w_dense,
          w_inf1 = cluster$w_inf1, w_inf0 = cluster$w_inf0,
          params_u = config$params_u, params_dense = config$params_dense,
          levels = config$levels %||% 5L
        ))
      }), recursive = FALSE)
      continuous[[rep_i]] <- do.call(cbind, lapply(cells, `[[`, "continuous"))[, shuffle_idx, drop = FALSE]
      ordinal[[rep_i]] <- do.call(cbind, lapply(cells, `[[`, "ordinal"))[, shuffle_idx, drop = FALSE]
      dimnames(continuous[[rep_i]]) <- list(paste0("Feature_", seq_len(config$n_rows)), paste0("Cell_", seq_len(total_cells)))
      dimnames(ordinal[[rep_i]]) <- dimnames(continuous[[rep_i]])
    }
    names(continuous) <- names(ordinal) <- paste0("Rep_", seq_len(n_reps))
    list(continuous = continuous, ordinal = ordinal)
  })
  out
}

#' Simulate clustered beta-valued data
#'
#' @param n Number of cells.
#' @param p Number of features.
#' @param k Number of clusters.
#' @param signal Separation between cluster means.
#' @param phi Beta-distribution dispersion parameter.
#' @param p0,p1 Zero- and one-inflation probabilities.
#' @param preprocess Whether to apply Seurat preprocessing.
#' @param nfeatures Number of variable features requested from Seurat.
#' @return A list containing the raw labelled data and the modelling matrix.
simulate_clustered_beta_data <- function(n = 100L, p = 1000L, k = 5L,
                                         signal = 1, phi = 0.05, p0 = 0.1,
                                         p1 = 0.1, preprocess = FALSE,
                                         nfeatures = 500L) {
  if (phi <= 0 || phi >= 1 || p0 < 0 || p1 < 0 || p0 + p1 > 1) {
    stop("Require 0 < phi < 1 and valid zero/one inflation probabilities.", call. = FALSE)
  }
  labels <- sample.int(k, n, replace = TRUE)
  means <- stats::plogis(0.5 + seq(-signal, signal, length.out = k))
  x <- matrix(NA_real_, nrow = n, ncol = p)
  for (i in seq_len(n)) {
    mu <- means[labels[i]]
    values <- stats::rbeta(p, mu * (1 - phi) / phi, (1 - mu) * (1 - phi) / phi)
    u <- stats::runif(p)
    values[u < p0] <- 0
    values[u > 1 - p1] <- 1
    x[i, ] <- values
  }
  rownames(x) <- paste0("Cell_", seq_len(n)); colnames(x) <- paste0("X", seq_len(p))
  raw <- data.frame(x, cluster = labels, check.names = FALSE)
  if (!preprocess) return(list(raw = raw, mat = x))
  seu <- seurat_preprocess(t(x), nfeatures = nfeatures)
  mat <- t(as.matrix(Seurat::GetAssayData(seu, layer = "scale.data")[Seurat::VariableFeatures(seu), , drop = FALSE]))
  list(raw = raw[rownames(mat), , drop = FALSE], mat = mat)
}
