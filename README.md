
# SMORE

### Joint Dimension Reduction and Cell Population Discovery on Single-Cell Methylome Data

SMORE is an R package for joint dimension reduction and cell population discovery in single-cell methylation data.

SMORE implements a Bayesian ordinal factor model with a mixture of finite mixtures (MFM) prior. Model inference is performed using Markov chain Monte Carlo (MCMC) algorithms implemented in C++ with Rcpp and RcppArmadillo.

## Installation

SMORE is currently under development.

To install the package from a local source directory:

```r
install.packages("devtools")
devtools::install("path/to/SMORE")
```

Load the package:

```r
library(SMORE)
```

## Input Data

SMORE accepts a numeric methylation level matrix with:

- Rows representing CpG sites.
- Columns representing cells.
- Methylation levels ranging from 0 to 1.

The input matrix must not contain missing or non-finite values.

Before model fitting, continuous methylation levels are converted into five ordinal categories using thresholds of 0.2, 0.4, 0.6, and 0.8.

## Quick Start

The following example demonstrates how to fit the SMORE model using a small simulated input matrix.

```r
library(SMORE)

set.seed(123)

# Example data: 20 CpG sites and 8 cells
W <- matrix(
  runif(20 * 8),
  nrow = 20,
  ncol = 8
)

# Fit the SMORE model
fit <- fit_smore(
  W = W,
  q = 2,
  n_iter = 30,
  n_burn = 10,
  K_init = 2,
  K_plus_max = 4,
  K_sum_max = 20
)

# Extract factor loadings
B <- fit$B

# Extract latent factor scores
eta <- fit$eta

# Extract cell cluster assignments
clusters <- fit$dahl_cluster

# Inspect clustering results
table(clusters)

# Examine posterior samples of cluster counts
table(fit$K_plus_trace[seq_len(fit$n_save)])
```

The small number of MCMC iterations above is intended only to demonstrate package functionality. For real data analysis, an appropriate MCMC configuration and convergence assessment are required.

## Main Outputs

The `fit_smore()` function returns a named list containing the fitted model results.

| Output | Description |
|---|---|
| `B` | Factor loading matrix from the final MCMC iteration |
| `eta` | Latent factor scores from the final MCMC iteration |
| `gamma` | Ordinal cutpoints |
| `xi` | Cell cluster assignments from the final iteration |
| `K_plus` | Number of clusters in the final iteration |
| `xi_trace` | Saved posterior samples of cluster assignments |
| `K_plus_trace` | Saved samples of the number of clusters |
| `loglik_trace` | Saved log-likelihood values |

Note that `B` and `eta` represent the final MCMC draw rather than posterior means.

## Documentation

For detailed information about the model parameters and function arguments, see:

```r
?fit_smore
```

## Citation

Citation information will be provided upon publication of the associated manuscript.

## Fixed covariance-scale calibration

The component prior is `Sigma_k ~ IW(q + nu0_add, S0)`, with
`mu_k | Sigma_k ~ N(0, Sigma_k / kappa0)`.
Defaults are `nu0_add = 2` and `S0_scale_mult = 1`.
`q` denotes factor dimension, not the occupied cluster count.

Before MCMC, the pooled within-cluster covariance of the initial K-means
partition is multiplied by `max(nu0_add - 1, 1) * S0_scale_mult`, with a
small diagonal adjustment. This full matrix is held fixed during sampling
and returned as `fit$S0`. It is not constrained to a multiple of the identity.
If K-means fails or no pooled degrees of freedom are available, the original
fallback uses the total initial factor covariance times
`max(nu0_add - 1, 1)`, plus a diagonal adjustment; `S0_scale_mult` does not
apply to this fallback.

This is a data-driven plug-in prior calibration. Different initializations
can yield different S0 matrices; separate fits must not automatically be
pooled as chains targeting the same posterior. No shared scalar s is sampled.
Calls from the previous hierarchical version must remove `a_s`, `b_s`, and
`s_init`; its fitted results describe a different model.

| Additional output | Meaning |
|---|---|
| `S0` | Fixed calibrated covariance-prior scale matrix |
| `dahl_cluster`, `psm` | Dahl assignments and posterior similarity matrix |
| `dahl_index`, `dahl_iteration`, `dahl_loss` | Representative draw and losses |
| `mu_trace`, `variance_trace` | Raw cluster parameter matrices, as before |
| `mean_trace`, `variance_trace_aligned` | Matched cluster-by-factor-by-draw arrays |
| `ari_trace` | ARI per draw, only when true_labels is supplied |
| `gamma_trace` | Cutpoint draws, including fixed endpoints |
| `mu`, `Sigma` | Final cluster means and full covariance matrices |
| `post_burn_iteration` | Original iteration number for every saved draw |
| `runtime_sec`, `settings`, `rng_start`, `rng_end` | Timing and reproducibility |

All allocation draws are saved. Exact Dahl estimation is enabled by default;
it costs O(n^2 * n_save) time and O(n^2) memory. It can be disabled with
`compute_dahl = FALSE`. Matching uses Dahl labels by default or optional
`true_labels`. Reference labels are used only after fitting. Raw labels may
switch; unmatched reference clusters receive NA in matched arrays.

`loglik_trace` is the conditional ordinal data likelihood, not a marginal
likelihood or posterior density. `B` and `eta` remain final draws; their full
traces and full covariance traces are not stored by default.

```r
fit <- fit_smore(W, q = 5, n_iter = 5000, n_burn = 2500,
                 nu0_add = 2, S0_scale_mult = 1, seed = 123)
saveRDS(fit, "smore_fit.rds")
fit$S0
plot(fit$post_burn_iteration, fit$K_plus_trace, type = "l")
plot(fit$post_burn_iteration, fit$loglik_trace, type = "l")
```

## Manuscript notation

| Manuscript | Code | Meaning |
|---|---|---|
| q | `q`, `fit$q` | Latent factor dimension |
| K | `K` inside the V_n sum | Total mixture component count, integrated out |
| K_+ | `fit$K_plus`, `fit$K_plus_trace` | Occupied cluster count |
| xi | `fit$xi`, `fit$xi_trace` | Cell cluster allocations |
| Z | C++ `Z` | Augmented Gaussian measurements |
| K_init | `K_init` | Initial cluster count |
| occupied-count cap | `K_plus_max` | Computational occupied-cluster limit |
| total-count sum limit | `K_sum_max` | Truncation of the sum over total K |

The covariance prior is `IW(q + nu0_add, S0)`, with fixed calibrated S0. Total K and the mixture
weights are integrated out, so K_plus_trace must not be called a trace
of total K. B has dimension p by q; eta has dimension q by n.

Old outputs `z_trace`, `z_clust`, `nclust_trace`, `n_clust`,
`nclust_mode`, and `cluster_count_prob` remain aliases for existing plotting
scripts. They refer to allocations/counts, not Gaussian Z. `dahl_cluster`
is preserved and also available as `xi_dahl`. New examples use q. Passing
the old argument K as dimension or K_max_cluster produces a migration
warning; supplying both old and new names is an error.
