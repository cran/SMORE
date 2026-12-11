#' Fit the SMORE Model
#'
#' @description Fit an ordinal factor model with a mixture of finite mixtures
#'   (MFM) prior and a fixed, data-calibrated covariance scale matrix.
#' @details Methylation levels are converted to five ordinal categories at
#'   thresholds 0.2, 0.4, 0.6, and 0.8. The covariance prior is
#'   \eqn{\Sigma_k \sim IW(q+nu0\_add,S_0)}, and the conditional prior for
#'   the component mean is normal with mean zero and covariance
#'   \eqn{\Sigma_k/\kappa_0}.
#'
#'   Before MCMC, K-means is applied to the initial factor scores. The pooled
#'   within-cluster covariance is the sum of within-cluster scatter matrices
#'   divided by the sum of (cluster size - 1), over clusters with at least two
#'   observations. S0 is this covariance multiplied by
#'   `max(nu0_add - 1, 1) * S0_scale_mult`, with a small diagonal adjustment
#'   for numerical stability. If K-means fails or no pooled degrees of freedom
#'   are available, the fallback uses the overall initial factor covariance
#'   multiplied by `max(nu0_add - 1, 1)`, plus a diagonal adjustment; as in
#'   the original implementation, S0_scale_mult does not affect this fallback.
#'   S0 is held fixed throughout sampling and returned in the fitted object.
#'   This is a data-driven plug-in prior calibration, not a scale hyperprior.
#'   It depends on initialization, so independent calls may use different S0
#'   matrices and should not automatically be pooled as chains of one posterior.
#'
#'   All traces exclude burn-in, with no thinning except optional likelihood
#'   evaluation skipping. `loglik_trace` is the conditional ordinal data
#'   log-likelihood given the current loadings, factors and cutpoints; it is
#'   not a marginal likelihood or log posterior. `B` and `eta` are final draws.
#'
#'   Raw cluster parameter rows use the labels in the corresponding column of
#'   `xi_trace`; they are not aligned across iterations. `mean_trace` and
#'   `variance_trace_aligned` use maximum-overlap one-to-one matching to
#'   `true_labels`, if supplied, or otherwise the Dahl partition. Unmatched
#'   reference clusters have NA entries. This matching is a plotting aid;
#'   split/merge draws need not have a unique cluster correspondence.
#'   Reference labels never enter the sampler or the Dahl calculation.
#'
#'   Notation follows the manuscript: q is factor dimension, K is total
#'   mixture component count, K_plus is occupied component count, xi is the
#'   allocation vector, and Z is the augmented Gaussian measurement matrix.
#'   K and mixture weights are integrated out in this sampler. Therefore
#'   K_plus_trace is not a trace of total K; no fit$K or total-K trace is returned.
#'   K_sum_max truncates the sum over total K when computing V_n(t).
#'   K_init is the initial cluster count, as in the manuscript.
#'
#'   Old output names remain aliases for plotting compatibility: z_clust=xi,
#'   z_trace=xi_trace, n_clust=K_plus, nclust_trace=K_plus_trace,
#'   nclust_mode=K_plus_mode and cluster_count_prob=K_plus_prob.
#'   Use the new names in new code; the old z names do not refer to Gaussian Z.
#'
#'   Exact Dahl estimation takes O(n^2 * n_save) time and O(n^2) memory.
#'   Use `compute_dahl = FALSE` to skip it for large data. Cluster allocation
#'   traces are always retained. The loading constraint remains the original
#'   positive lower triangular constraint, not a unit diagonal constraint.
#'
#' @param W Numeric methylation matrix: CpG sites in rows, cells in columns;
#'   finite values in `[0,1]`, without missing data.
#' @param K Deprecated alias for q, accepted with a warning for old scripts.
#'   This legacy argument is not the paper's total component count.
#' @param K_max_cluster Deprecated alias for K_plus_max.
#' @param q Number of latent factors (dimension of each covariance matrix).
#' @param n_iter Total MCMC iterations.
#' @param n_burn Burn-in iterations, strictly less than `n_iter`.
#' @param K_init Initial number of clusters for K-means.
#' @param sigma_B Prior standard deviation for factor loadings.
#' @param alpha_mfm MFM Dirichlet concentration parameter.
#' @param K_plus_max Maximum number of occupied clusters.
#' @param kappa0 Prior precision scaling for cluster means.
#' @param nu0_add Finite offset greater than 1 defining the inverse-Wishart
#'   degrees of freedom as q + nu0_add. Default is 2.
#' @param lambda_pois Poisson parameter for component count minus one.
#' @param S0_scale_mult Positive multiplier of the pooled within-cluster
#'   covariance used to calibrate S0. Default is 1. See details for the fallback.
#' @param K_sum_max Upper truncation for the MFM coefficient sum, at least
#'   `K_plus_max + 1`.
#' @param loglik_every Evaluate likelihood at retained draw 1 and then every
#'   `loglik_every` draws; intervening entries are NA.
#' @param compute_dahl Compute the Dahl partition and posterior similarity
#'   matrix (PSM), by default TRUE.
#' @param true_labels Optional vector of reference labels, in W column order,
#'   used only for post-fit parameter matching and adjusted Rand indices.
#' @param verbose Print progress and a short final summary.
#' @param print_every MCMC progress printing interval.
#' @param seed Optional nonnegative integer seed. With NULL, use the current
#'   R random number generator state, allowing external `set.seed()` control.
#'
#' @return A named list containing:
#' \describe{
#'   \item{B, eta, gamma}{Final loadings (p by q), factors (q by n), and six
#'     cutpoints, including infinite endpoints and the fixed zero cutpoint.}
#'   \item{z_clust, z_trace, n_clust, nclust_trace, nclust_mode, cluster_count_prob}{
#'     Compatibility aliases of xi, xi_trace, K_plus, K_plus_trace,
#'     K_plus_mode and K_plus_prob, respectively.}
#'   \item{xi_dahl}{Alias of dahl_cluster using the paper's allocation notation.}
#'   \item{xi, K_plus}{Final assignments and occupied cluster count.}
#'   \item{mu, Sigma}{Final means (q by K_plus) and covariances
#'     (q by q by K_plus).}
#'   \item{xi_trace}{Integer n by n_save allocation matrix, labels starting at 1.}
#'   \item{K_plus_trace, loglik_trace}{Cluster counts and conditional ordinal
#'     log-likelihoods for each retained draw.}
#'   \item{mu_trace, variance_trace}{Raw (K_plus_max * q) by n_save matrices.
#'     Row `(k-1)*q+d` is dimension d of cluster k; unused rows are NA. Variances
#'     contain covariance diagonals only.}
#'   \item{S0}{Fixed q by q positive-definite prior scale matrix calibrated
#'     before MCMC. The same matrix is used in all iterations of this fit.}
#'   \item{gamma_trace}{Six by n_save cutpoint matrix.}
#'   \item{dahl_cluster, dahl_index, dahl_iteration, dahl_loss, psm}{Dahl
#'     assignments, retained-draw index, original iteration, loss vector,
#'     and n by n PSM. NULL when compute_dahl is FALSE. Ties select the first
#'     minimum. The estimate uses all retained allocation draws.}
#'   \item{mean_trace, variance_trace_aligned}{Reference-aligned arrays with
#'     dimensions reference cluster by latent dimension by retained draw.
#'     NULL if neither reference labels nor a Dahl partition are available.}
#'   \item{trace_reference, reference_labels}{Matching reference and labels.}
#'   \item{ari_trace}{Adjusted Rand index against true_labels per draw;
#'     NULL when true_labels are not supplied.}
#'   \item{post_burn_iteration, n_save}{Original iteration numbers and retained
#'     sample count.}
#'   \item{n, p, q, n_iter, n_burn, loglik_every}{Dimensions and run settings.}
#'   \item{runtime_sec, mcmc_runtime_sec}{Elapsed total fit and sampler time.}
#'   \item{K_plus_prob, K_plus_mode}{Posterior occupied-count
#'     probabilities and their mode (smallest count if tied).}
#'   \item{log_Vn, log_Vn_ratio}{MFM log coefficients and successive log ratios.}
#'   \item{settings, call, rng_start, rng_end, rng_kind, package_version}{Run
#'     configuration and reproducibility metadata. RNG states are captured
#'     immediately before and after sampling.}
#' }
#' @examples
#' set.seed(123)
#' W <- matrix(runif(20 * 8), nrow = 20)
#' fit <- fit_smore(W, q = 2, n_iter = 30, n_burn = 10,
#'                  K_init = 2, K_plus_max = 4, K_sum_max = 20,
#'                  verbose = FALSE)
#' table(fit$dahl_cluster)
#' plot(fit$post_burn_iteration, fit$K_plus_trace, type = "l")
#' @export
fit_smore <- function(
    W, q = 10, n_iter = 2000, n_burn = 1000, K_init = 10,
    sigma_B = 5.0, alpha_mfm = 1.0, K_plus_max = 40,
    kappa0 = 0.1, nu0_add = 2.0, lambda_pois = 9.0,
    S0_scale_mult = 1.0, K_sum_max = 200, loglik_every = 1,
    compute_dahl = TRUE,
    true_labels = NULL, verbose = FALSE, print_every = 100, seed = NULL,
    K = NULL, K_max_cluster = NULL
) {
  call <- match.call()
  # Compatibility applies only to explicit old argument names. K is never
  # returned as a factor dimension: in the paper K is total component count.
  if (!missing(K)) {
    if (!missing(q)) stop("Supply q only; do not supply both q and legacy K.")
    warning("K as factor dimension is deprecated; use q. Paper K denotes total mixture components.",
            call. = FALSE)
    q <- K
  }
  if (!missing(K_max_cluster)) {
    if (!missing(K_plus_max))
      stop("Supply K_plus_max only; do not also supply legacy K_max_cluster.")
    warning("K_max_cluster is deprecated; use K_plus_max for the occupied-cluster cap.",
            call. = FALSE)
    K_plus_max <- K_max_cluster
  }
  t0 <- proc.time()[[3L]]
  W <- as.matrix(W)
  if (!is.numeric(W) || anyNA(W) || any(!is.finite(W)))
    stop("W must be a finite numeric matrix without missing values.")
  if (any(W < 0 | W > 1)) stop("W must contain values in [0,1].")
  if (ncol(W) < 2L || nrow(W) < 1L)
    stop("W must have at least one row and two columns.")
  integers <- list(q = q, n_iter = n_iter, n_burn = n_burn, K_init = K_init,
                   K_plus_max = K_plus_max, K_sum_max = K_sum_max,
                   loglik_every = loglik_every, print_every = print_every)
  for (nm in names(integers)) {
    x <- integers[[nm]]
    lower <- if (nm == "n_burn") 0 else 1
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
        x < lower || x != floor(x) || x >= .Machine$integer.max)
      stop(nm, " must be a finite integer >= ", lower, ".")
  }
  if (q > nrow(W)) stop("q must satisfy 1 <= q <= nrow(W).")
  if (n_burn >= n_iter) stop("n_burn must be less than n_iter.")
  if (K_sum_max < K_plus_max + 1)
    stop("K_sum_max must be at least K_plus_max + 1.")
  scales <- list(sigma_B = sigma_B, alpha_mfm = alpha_mfm, kappa0 = kappa0,
                 lambda_pois = lambda_pois, S0_scale_mult = S0_scale_mult)
  for (nm in names(scales)) {
    x <- scales[[nm]]
    if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0)
      stop(nm, " must be a finite positive number.")
  }
  if (!is.numeric(nu0_add) || length(nu0_add) != 1L ||
      !is.finite(nu0_add) || nu0_add <= 1)
    stop("nu0_add must be a finite number greater than 1.")
  for (nm in c("compute_dahl", "verbose")) {
    x <- get(nm)
    if (!is.logical(x) || length(x) != 1L || is.na(x))
      stop(nm, " must be TRUE or FALSE.")
  }
  if (!is.null(true_labels) &&
      (!is.atomic(true_labels) || !is.null(dim(true_labels)) ||
       length(true_labels) != ncol(W) || anyNA(true_labels)))
    stop("true_labels must be a nonmissing vector of length ncol(W).")
  if (!is.null(seed)) {
    if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
        seed < 0 || seed > .Machine$integer.max || seed != floor(seed))
      stop("seed must be NULL or a nonnegative integer.")
    set.seed(seed)
  }
  # Initialize R's RNG only when needed, then retain the exact sampler state.
  if (!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
    invisible(stats::runif(1))
  rng_start <- get(".Random.seed", envir = .GlobalEnv)
  rng_kind <- RNGkind()
  Y <- to_ordinal(W)
  tm <- proc.time()[[3L]]
  res <- ordinal_factor_mfm_mcmc(
    Y = Y, q = q, n_iter = n_iter, n_burn = n_burn, K_init = K_init,
    sigma_B = sigma_B, alpha_mfm = alpha_mfm, K_plus_max = K_plus_max,
    kappa0 = kappa0, lambda_pois = lambda_pois, nu0_add = nu0_add,
    S0_scale_mult = S0_scale_mult, K_sum_max = K_sum_max, loglik_every = loglik_every,
    verbose = verbose, print_every = print_every)
  res$mcmc_runtime_sec <- proc.time()[[3L]] - tm
  res$rng_end <- get(".Random.seed", envir = .GlobalEnv)
  # RcppArmadillo column vectors are normalized to plain R vectors.
  for (nm in c("xi", "K_plus_trace")) res[[nm]] <- as.integer(res[[nm]])
  for (nm in c("gamma", "loglik_trace", "log_Vn", "log_Vn_ratio"))
    res[[nm]] <- as.numeric(res[[nm]])
  res$post_burn_iteration <- seq.int(n_burn + 1L, n_iter)
  res$n <- ncol(W)
  res$p <- nrow(W)
  res$q <- q
  res$n_iter <- n_iter
  res$n_burn <- n_burn
  res$loglik_every <- loglik_every
  res$K_plus_prob <- prop.table(table(res$K_plus_trace))
  res$K_plus_mode <- as.integer(names(which.max(res$K_plus_prob)))
  res[c("dahl_cluster", "dahl_index", "dahl_iteration", "dahl_loss", "psm")] <-
    rep(list(NULL), 5L)
  if (compute_dahl) {
    if (verbose) message("Computing the Dahl partition from all retained draws...")
    dahl <- dahl_partition_cpp(res$xi_trace)
    res$dahl_cluster <- as.integer(dahl$xi_dahl)
    res$dahl_index <- as.integer(dahl$best_m)
    res$dahl_iteration <- res$post_burn_iteration[res$dahl_index]
    res$dahl_loss <- as.numeric(dahl$loss)
    res$psm <- dahl$psm
  }
  reference <- if (!is.null(true_labels)) true_labels else res$dahl_cluster
  res$trace_reference <- if (!is.null(true_labels)) "true_labels" else
    if (compute_dahl) "dahl" else "none"
  res["reference_labels"] <- list(reference)
  res[c("mean_trace", "variance_trace_aligned", "ari_trace")] <- rep(list(NULL), 3L)
  if (!is.null(reference)) {
    aligned <- .smore_align_traces(res, reference, q)
    res$mean_trace <- aligned$mean_trace
    res$variance_trace_aligned <- aligned$variance_trace
  }
  if (!is.null(true_labels))
    res$ari_trace <- apply(res$xi_trace, 2L, function(z)
      mclust::adjustedRandIndex(true_labels, z))
  res$settings <- c(integers, scales,
                   list(nu0_add = nu0_add, nu0 = q + nu0_add,
                        S0_method = "fixed_data_calibrated",
                        m0 = rep(0, q), compute_dahl = compute_dahl,
                        verbose = verbose, seed = seed))
  res$z_clust <- res$xi
  res$z_trace <- res$xi_trace
  res$n_clust <- res$K_plus
  res$nclust_trace <- res$K_plus_trace
  res$nclust_mode <- res$K_plus_mode
  res$cluster_count_prob <- res$K_plus_prob
  res["xi_dahl"] <- list(res$dahl_cluster)
  res$call <- call
  res$rng_start <- rng_start
  res$rng_kind <- rng_kind
  res$package_version <- as.character(utils::packageVersion("SMORE"))
  res$runtime_sec <- proc.time()[[3L]] - t0
  if (verbose) {
    message(sprintf(
      "Elapsed: %.1f seconds; final clusters: %d; posterior mode: %d",
      res$runtime_sec, res$K_plus, res$K_plus_mode
    ))
  }
  res
}

.smore_align_traces <- function(res, reference, q) {
  reference <- factor(reference)
  G <- nlevels(reference)
  means <- array(NA_real_, c(G, q, res$n_save), dimnames = list(
    cluster = levels(reference), latent_dimension = paste0("dim_", seq_len(q)),
    iteration = as.character(res$post_burn_iteration)))
  variances <- means
  for (m in seq_len(res$n_save)) {
    labels <- sort(unique(res$xi_trace[, m]))
    tab <- table(factor(res$xi_trace[, m], levels = labels), reference)
    size <- max(nrow(tab), ncol(tab))
    overlap <- matrix(0, size, size)
    overlap[seq_len(nrow(tab)), seq_len(ncol(tab))] <- tab
    match <- as.integer(clue::solve_LSAP(overlap, maximum = TRUE))
    for (r in seq_along(labels)) {
      g <- match[r]
      if (g <= G && tab[r, g] > 0) {
        rows <- (labels[r] - 1L) * q + seq_len(q)
        means[g, , m] <- res$mu_trace[rows, m]
        variances[g, , m] <- res$variance_trace[rows, m]
      }
    }
  }
  list(mean_trace = means, variance_trace = variances)
}
