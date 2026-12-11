`%||%` <- function(x, y) if (is.null(x)) y else x

.positive_integer <- function(x, name) {
  if (length(x) != 1L || !is.finite(x) || x < 1 || x != as.integer(x)) stop(name, " must be a positive integer.", call. = FALSE)
  as.integer(x)
}
.validate_beta_params <- function(x, name) {
  if (!all(c("a", "b") %in% names(x)) || any(!is.finite(x[c("a", "b")])) || any(x[c("a", "b")] <= 0)) {
    stop(name, " must contain positive named values 'a' and 'b'.", call. = FALSE)
  }
}
.validate_method_names <- function(x, registry, label) {
  bad <- setdiff(x, names(registry)); if (length(bad)) stop("Unknown ", label, " method(s): ", paste(bad, collapse = ", "), call. = FALSE)
}
.prepare_matrix <- function(x, features_in_rows) {
  x <- as.matrix(x); storage.mode(x) <- "double"
  if (features_in_rows) x <- t(x)
  if (any(!is.finite(x))) stop("data_mat contains missing or non-finite values; impute before benchmarking.", call. = FALSE)
  if (nrow(x) < 3L || ncol(x) < 2L) stop("data_mat is too small for benchmarking.", call. = FALSE)
  x
}
.cluster_accuracy <- function(predicted, truth) {
  tab <- table(predicted, truth); size <- max(dim(tab)); square <- matrix(0L, size, size)
  square[seq_len(nrow(tab)), seq_len(ncol(tab))] <- tab
  assignment <- clue::solve_LSAP(square, maximum = TRUE)
  sum(square[cbind(seq_len(size), assignment)]) / length(truth)
}
.pair_counts <- function(truth, predicted) {
  tab <- table(truth, predicted)
  choose2 <- function(z) z * (z - 1) / 2
  tp <- sum(choose2(tab)); fp <- sum(choose2(colSums(tab))) - tp; fn <- sum(choose2(rowSums(tab))) - tp
  c(tp = tp, fp = fp, fn = fn)
}
.fowlkes_mallows <- function(truth, predicted) {
  counts <- .pair_counts(truth, predicted)
  denominator <- sqrt((counts[["tp"]] + counts[["fp"]]) * (counts[["tp"]] + counts[["fn"]]))
  if (denominator == 0) return(NA_real_)
  counts[["tp"]] / denominator
}
.entropy <- function(x) {
  probability <- as.numeric(table(x)) / length(x)
  -sum(probability * log(probability))
}
.mutual_information <- function(truth, predicted) {
  tab <- table(truth, predicted); joint <- tab / sum(tab)
  expected <- outer(rowSums(joint), colSums(joint))
  occupied <- joint > 0
  sum(joint[occupied] * log(joint[occupied] / expected[occupied]))
}
.homogeneity <- function(truth, predicted) {
  entropy <- .entropy(truth)
  if (entropy == 0) return(1)
  .mutual_information(truth, predicted) / entropy
}
.completeness <- function(truth, predicted) {
  entropy <- .entropy(predicted)
  if (entropy == 0) return(1)
  .mutual_information(truth, predicted) / entropy
}

#' Mean-impute matrix columns
#' @param x Numeric matrix.
#' @return The matrix with missing entries replaced by column means.
mean_impute <- function(x) {
  x <- as.matrix(x)
  for (j in seq_len(ncol(x))) {
    missing <- is.na(x[, j])
    if (any(missing)) {
      value <- mean(x[, j], na.rm = TRUE)
      if (!is.finite(value)) stop("Column ", j, " contains only missing values.", call. = FALSE)
      x[missing, j] <- value
    }
  }
  x
}

#' Preprocess a feature-by-cell matrix with Seurat
#' @param data_mat Numeric feature-by-cell matrix.
#' @param nfeatures Number of variable features.
#' @param normalize Whether to normalize the data.
#' @param scale Whether to scale variable features.
#' @return A Seurat object.
seurat_preprocess <- function(data_mat, nfeatures = 500L, normalize = TRUE, scale = TRUE) {
  if (!requireNamespace("Seurat", quietly = TRUE) || !requireNamespace("Matrix", quietly = TRUE)) {
    stop("Seurat preprocessing requires packages 'Seurat' and 'Matrix'.", call. = FALSE)
  }
  sparse <- methods::as(data_mat, "dgCMatrix")
  object <- Seurat::CreateSeuratObject(counts = sparse)
  if (normalize) object <- Seurat::NormalizeData(object, verbose = FALSE)
  object <- Seurat::FindVariableFeatures(object, selection.method = "vst", nfeatures = nfeatures, verbose = FALSE)
  if (scale) object <- Seurat::ScaleData(object, features = Seurat::VariableFeatures(object), verbose = FALSE)
  object
}
