#' List Available Benchmark Methods
#'
#' @description
#' Lists the dimension-reduction and clustering methods available in the
#' SMORE benchmarking framework.
#'
#' @return
#' A named list with two components:
#' \describe{
#'   \item{dimension_reduction}{Character vector of available
#'     dimension-reduction methods.}
#'   \item{clustering}{Character vector of available clustering methods.}
#' }
#'
#' @details
#' Available dimension-reduction methods include PCA, ICA, NMF, UMAP,
#' and t-SNE. Available clustering methods include K-means,
#' hierarchical clustering, Gaussian mixture models (GMM), DBSCAN,
#' Louvain clustering, and Leiden clustering.
#'
#' Some methods require optional R packages to be installed.
#'
#' @examples
#' available_benchmark_methods()
#'
#' @export
available_benchmark_methods <- function() list(
  dimension_reduction = names(.dimension_methods()),
  clustering = names(.clustering_methods())
)

.dimension_methods <- function() list(
  PCA = function(x, k) stats::prcomp(x, center = TRUE, scale. = TRUE)$x[, seq_len(min(k, nrow(x) - 1L, ncol(x))), drop = FALSE],
  ICA = function(x, k) {
    if (!requireNamespace("fastICA", quietly = TRUE)) stop("Method ICA requires package 'fastICA'.")
    fastICA::fastICA(x, n.comp = k)$S
  },
  NMF = function(x, k) NMF::basis(NMF::nmf(as.matrix(x), k, method = "brunet", .options = "t")),
  UMAP = function(x, k) {
    x <- as.matrix(x); x[!is.finite(x)] <- 0
    as.matrix(umap::umap(x, n_components = k)$layout)
  },
  tSNE = function(x, k) Rtsne::Rtsne(x, dims = min(2L, k),
                                      perplexity = max(1, min(30, floor((nrow(x) - 1) / 3))),
                                      check_duplicates = FALSE)$Y
)

.clustering_methods <- function() list(
  Kmeans = function(x, k) stats::kmeans(x, centers = k, nstart = 5)$cluster,
  Hierarchical = function(x, k) stats::cutree(stats::hclust(stats::dist(x), method = "average"), k = k),
  GMM = function(x, k) mclust::Mclust(x, G = k, verbose = FALSE)$classification,
  DBSCAN = function(x, k = NULL) dbscan::hdbscan(x, minPts = 3)$cluster,
  Louvain = function(x, k = NULL) {
    neighbours <- FNN::get.knn(x, k = min(10L, nrow(x) - 1L))$nn.index
    edges <- do.call(rbind, lapply(seq_len(nrow(neighbours)), function(i) cbind(i, neighbours[i, ])))
    graph <- igraph::graph_from_edgelist(edges, directed = FALSE)
    as.vector(igraph::membership(igraph::cluster_louvain(graph)))
  },
  Leiden = function(x, k = 10L) {
    neighbours <- FNN::get.knn(x, k = min(k %||% 10L, nrow(x) - 1L))$nn.index
    edges <- list(); weights <- numeric()
    for (i in seq_len(nrow(neighbours))) for (j in neighbours[i, ]) {
      shared <- length(intersect(neighbours[i, ], neighbours[j, ]))
      if (shared > 0L) { edges[[length(edges) + 1L]] <- c(i, j); weights <- c(weights, shared) }
    }
    graph <- igraph::graph_from_edgelist(do.call(rbind, edges), directed = FALSE)
    igraph::E(graph)$weight <- weights
    graph <- igraph::simplify(graph, edge.attr.comb = "mean")
    leidenbase::leiden_find_partition(graph, resolution_parameter = 0.3)$membership
  }
)

#' Select a PCA dimension count by cumulative explained variance
#' @param x Numeric matrix with observations in rows.
#' @param variance_threshold Target cumulative explained variance.
#' @param max_dimensions Upper bound on selected dimensions.
#' @return An integer dimension count.
auto_dimension_count <- function(x, variance_threshold = 0.8, max_dimensions = 5000L) {
  fit <- stats::prcomp(x, center = TRUE, scale. = TRUE)
  cumulative <- cumsum(fit$sdev^2) / sum(fit$sdev^2)
  max(2L, min(which(cumulative >= variance_threshold)[1L], max_dimensions, ncol(x), nrow(x) - 1L))
}

#' Estimate a cluster count using the gap statistic
#' @param x Numeric matrix with observations in rows.
#' @param method One of `Kmeans`, `Hierarchical`, or `GMM`.
#' @param max_clusters Maximum candidate cluster count.
#' @param bootstraps Number of gap-statistic bootstrap samples.
#' @return An integer cluster count, or `NULL` for methods that do not use one.
auto_cluster_count <- function(x, method, max_clusters = 8L, bootstraps = 20L) {
  if (!method %in% c("Kmeans", "Hierarchical", "GMM")) return(NULL)
  fun <- switch(method,
    Kmeans = function(z, k) list(cluster = stats::kmeans(z, centers = k, nstart = 5)$cluster),
    Hierarchical = function(z, k) list(cluster = stats::cutree(stats::hclust(stats::dist(z), method = "ward.D2"), k)),
    GMM = function(z, k) list(cluster = mclust::Mclust(z, G = k, verbose = FALSE)$classification)
  )
  gap <- tryCatch(cluster::clusGap(x, FUNcluster = fun, K.max = max_clusters,
                                   B = bootstraps, verbose = FALSE), error = function(e) NULL)
  if (is.null(gap)) return(3L)
  as.integer(cluster::maxSE(gap$Tab[, "gap"], gap$Tab[, "SE.sim"]))
}
