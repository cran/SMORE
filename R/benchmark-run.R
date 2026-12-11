#' Benchmark Dimension-Reduction and Clustering Methods with Known Labels
#'
#' @description
#' Evaluates combinations of dimension-reduction and clustering methods
#' when reference cluster labels are available.
#'
#' @param data_mat A numeric matrix containing feature measurements.
#' @param true_label A vector of reference cluster labels, one label for
#'   each cell.
#' @param replicate_id Optional identifier for the dataset or simulation
#'   replicate.
#' @param dimension_methods Character vector specifying dimension-reduction
#'   methods to evaluate. See [available_benchmark_methods()].
#' @param clustering_methods Character vector specifying clustering methods
#'   to evaluate. See [available_benchmark_methods()].
#' @param kdim Positive integer specifying the requested reduced dimension.
#' @param cluster_count Optional number of clusters for methods that require
#'   a prespecified cluster count. If `NULL`, the number of clusters is
#'   estimated automatically when applicable.
#' @param features_in_rows Logical. If `TRUE`, features are stored in rows
#'   and cells in columns. The matrix is transposed internally before
#'   benchmarking.
#' @param timeout Maximum number of seconds allowed for each clustering
#'   method.
#'
#' @return
#' A tibble containing the benchmark results. Output includes the
#' dimension-reduction and clustering methods, cluster assignments,
#' clustering performance measures, numbers of predicted and reference
#' clusters, and computation times.
#'
#' Performance measures include adjusted Rand index (ARI), normalized
#' mutual information (NMI), adjusted mutual information (AMI),
#' Fowlkes-Mallows index (FMI), completeness, homogeneity, and
#' clustering accuracy.
#'
#' @details
#' Each requested dimension-reduction method is combined with each
#' requested clustering method. Method combinations that fail or exceed
#' the specified timeout are omitted from the returned results.
#'
#' @examples
#' set.seed(123)
#'
#' x <- matrix(rnorm(30 * 10), nrow = 30, ncol = 10)
#' truth <- rep(1:3, each = 10)
#'
#' result <- benchmark_with_labels(
#'   data_mat = x,
#'   true_label = truth,
#'   dimension_methods = "PCA",
#'   clustering_methods = "Kmeans",
#'   kdim = 2,
#'   cluster_count = 3,
#'   features_in_rows = FALSE
#' )
#'
#' result
#'
#' @export
benchmark_with_labels <- function(data_mat, true_label, replicate_id = NULL,
                          dimension_methods = available_benchmark_methods()$dimension_reduction,
                          clustering_methods = available_benchmark_methods()$clustering,
                          kdim = 10L, cluster_count = NULL,
                          features_in_rows = TRUE, timeout = 500) {
  x <- .prepare_matrix(data_mat, features_in_rows)
  if (length(true_label) != nrow(x)) stop("true_label length must equal the number of cells.", call. = FALSE)
  dr_registry <- .dimension_methods(); cl_registry <- .clustering_methods()
  .validate_method_names(dimension_methods, dr_registry, "dimension"); .validate_method_names(clustering_methods, cl_registry, "clustering")
  output <- list(); index <- 1L; true_k <- length(unique(true_label))
  for (dr_name in dimension_methods) {
    dr_time <- system.time(reduced <- tryCatch(dr_registry[[dr_name]](x, kdim), error = function(e) NULL))[["elapsed"]]
    if (is.null(reduced)) next
    for (cl_name in clustering_methods) {
      k <- cluster_count %||% auto_cluster_count(reduced, cl_name)
      row <- tryCatch(R.utils::withTimeout({
        cl_time <- system.time(predicted <- cl_registry[[cl_name]](reduced, k))[["elapsed"]]
        predicted[predicted == 0] <- max(predicted) + 1L
        tibble::tibble(
          replicate_id = replicate_id %||% NA_character_, dataset = paste0("n", nrow(x), "_p", ncol(x)),
          dim_red = dr_name, clustering = cl_name, method_pair = paste(dr_name, cl_name, sep = " + "),
          kdim = kdim, kclt = k %||% NA_integer_, cluster_assignment = list(unname(predicted)),
          ARI = mclust::adjustedRandIndex(predicted, true_label), NMI = aricode::NMI(predicted, true_label),
          AMI = aricode::AMI(true_label, predicted), FMI = .fowlkes_mallows(true_label, predicted),
          Completeness = .completeness(true_label, predicted), Homogeneity = .homogeneity(true_label, predicted),
          k_true = true_k, k_pred = length(unique(predicted)), k_correct = length(unique(predicted)) == true_k,
          cluster_acc = .cluster_accuracy(predicted, true_label), time_dr = dr_time,
          time_cl = cl_time, time_total = dr_time + cl_time
        )
      }, timeout = timeout), error = function(e) NULL)
      if (!is.null(row)) { output[[index]] <- row; index <- index + 1L }
    }
  }
  if (!length(output)) return(tibble::tibble())
  do.call(rbind, output)
}

#' Benchmark Dimension-Reduction and Clustering Methods without Known Labels
#'
#' @description
#' Runs combinations of dimension-reduction and clustering methods when
#' reference cluster labels are unavailable.
#'
#' @param data_mat A numeric matrix containing feature measurements.
#' @param cluster_count Positive integer specifying the requested number
#'   of clusters for clustering methods that use a prespecified cluster
#'   count.
#' @param dimension_methods Character vector specifying dimension-reduction
#'   methods to evaluate. See [available_benchmark_methods()].
#' @param clustering_methods Character vector specifying clustering methods
#'   to evaluate. See [available_benchmark_methods()].
#' @param kdim Integer vector specifying one or more reduced dimensions
#'   to evaluate.
#' @param features_in_rows Logical. If `TRUE`, features are stored in rows
#'   and cells in columns. The matrix is transposed internally before
#'   benchmarking.
#' @param timeout Maximum number of seconds allowed for each clustering
#'   method.
#'
#' @return
#' A tibble containing the dataset identifier, dimension-reduction method,
#' clustering method, reduced dimension, requested clustering parameter,
#' predicted cluster assignments, and computation time.
#'
#' @details
#' Because reference labels are not supplied, external clustering
#' performance measures such as ARI and NMI are not calculated.
#'
#' Each requested dimension-reduction method is combined with each
#' requested clustering method for each value of `kdim`. Method
#' combinations that fail or exceed the specified timeout are omitted
#' from the returned results.
#'
#' @examples
#' set.seed(123)
#'
#' x <- matrix(rnorm(30 * 10), nrow = 30, ncol = 10)
#'
#' result <- benchmark_without_labels(
#'   data_mat = x,
#'   cluster_count = 3,
#'   dimension_methods = "PCA",
#'   clustering_methods = "Kmeans",
#'   kdim = 2,
#'   features_in_rows = FALSE
#' )
#'
#' result
#'
#' @export
benchmark_without_labels <- function(data_mat, cluster_count = 3L,
                                     dimension_methods = available_benchmark_methods()$dimension_reduction,
                                     clustering_methods = available_benchmark_methods()$clustering,
                                     kdim = c(50L, 100L, 400L), features_in_rows = TRUE,
                                     timeout = 300) {
  x <- .prepare_matrix(data_mat, features_in_rows); output <- list(); index <- 1L
  for (dimensions in kdim) for (dr_name in dimension_methods) {
    reduced <- tryCatch(.dimension_methods()[[dr_name]](x, dimensions), error = function(e) NULL)
    if (is.null(reduced)) next
    for (cl_name in clustering_methods) {
      row <- tryCatch(R.utils::withTimeout({
        elapsed <- system.time(predicted <- .clustering_methods()[[cl_name]](reduced, cluster_count))[["elapsed"]]
        predicted[predicted == 0] <- max(predicted) + 1L
        tibble::tibble(dataset = paste0("n", nrow(x), "_p", ncol(x)), dim_red = dr_name,
                       clustering = cl_name, kdim = dimensions, kclt = cluster_count,
                       cluster_assignment = list(unname(predicted)), time_total = elapsed)
      }, timeout = timeout), error = function(e) NULL)
      if (!is.null(row)) { output[[index]] <- row; index <- index + 1L }
    }
  }
  if (!length(output)) return(tibble::tibble())
  do.call(rbind, output)
}
