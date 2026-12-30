#' Cluster bootstrap inference for Gaussian graphical models
#'
#' Estimates sample partial correlations, cluster-bootstrap standard errors of
#' Fisher-transformed partial correlations, and BY-adjusted edge p-values.
#' Clusters (rather than individual rows) are resampled with replacement.
#'
#' @param dat Data frame with sample and cluster identifiers plus numeric nodes.
#' @param sample.id Name of sample ID column.
#' @param cluster.id Name of cluster ID column.
#' @param boot.size Number of bootstrap replicates.
#' @param cluster.sample.ratio Fraction of distinct clusters sampled per replicate.
#' @param replace Whether to sample clusters with replacement.
#' @param alpha Adjusted p-value threshold.
#' @param rho Nonnegative partial-correlation equivalence thresholds, less than 1.
#' @return A named list containing rho, num.edges, num.nodes, u, p.cor.mat,
#'   adj.mat.rho, pval.mat.rho, S.mat, K.mat, and bootstrap diagnostics.
#' @details The `rho = 0` p-values use a two-sided normal approximation.
#'   For `rho > 0`, the original tail-area formula is retained for backwards
#'   compatibility; its operating characteristics should be validated before
#'   interpreting it as a calibrated composite-null test.
#'   Covariance and precision matrices are estimated from pooled observations;
#'   clustering is accounted for in bootstrap uncertainty, not in the
#'   point-estimate covariance model. The returned adjacency matrices are
#'   selected graphs, not refitted sparse positive-definite precision matrices.
#' @examples
#' set.seed(42)
#' d <- data.frame(sample.id = seq_len(120),
#'                 cluster.id = rep(seq_len(40), each = 3),
#'                 x = rnorm(120), y = rnorm(120), z = rnorm(120))
#' fit <- clusterBootstrap(d, boot.size = 50, rho = c(0, 0.1))
#' fit$num.nodes
#' fit$u
#' @export
clusterBootstrap <- function(dat, sample.id = "sample.id", cluster.id = "cluster.id",
                             boot.size = 1000, cluster.sample.ratio = 1,
                             replace = TRUE, alpha = 0.05, rho = 0) {
  if (!is.data.frame(dat)) dat <- as.data.frame(dat)
  if (!is.character(sample.id) || length(sample.id) != 1L ||
      !is.character(cluster.id) || length(cluster.id) != 1L ||
      identical(sample.id, cluster.id) ||
      !all(c(sample.id, cluster.id) %in% names(dat))) {
    stop("Two distinct sample.id and cluster.id columns are required.")
  }
  if (anyNA(dat[[cluster.id]])) stop("Cluster IDs cannot contain missing values.")
  if (length(boot.size) != 1L || !is.finite(boot.size) ||
      boot.size < 2 || boot.size != as.integer(boot.size))
    stop("boot.size must be an integer >= 2.")
  if (length(cluster.sample.ratio) != 1L || !is.finite(cluster.sample.ratio) ||
      cluster.sample.ratio <= 0 || cluster.sample.ratio > 1)
    stop("cluster.sample.ratio must be in (0, 1].")
  if (!is.logical(replace) || length(replace) != 1L || is.na(replace))
    stop("replace must be TRUE or FALSE.")
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1)
    stop("alpha must be in (0, 1).")
  if (!is.numeric(rho) || !length(rho) || anyNA(rho) ||
      any(!is.finite(rho)) || any(rho < 0 | rho >= 1) || anyDuplicated(rho))
    stop("rho must contain unique finite values in [0, 1).")

  X <- dat[, !names(dat) %in% c(sample.id, cluster.id), drop = FALSE]
  if (ncol(X) < 2L || !all(vapply(X, is.numeric, logical(1))))
    stop("At least two numeric node columns are required.")
  if (anyNA(X) || any(!is.finite(as.matrix(X))))
    stop("Node variables must contain only finite, nonmissing values.")
  p <- ncol(X)
  n <- nrow(X)
  if (n <= p + 1L) stop("Need nrow(dat) > num.nodes + 1.")
  u <- colMeans(X)
  S.mat <- stats::cov(X)
  invert <- function(S) {
    tryCatch(solve(S), error = function(e)
      stop("Covariance matrix is singular; consider fewer nodes or regularization.", call. = FALSE))
  }
  K.mat <- invert(S.mat)
  partial_cor <- function(K) {
    D <- sqrt(diag(K))
    P <- -K / outer(D, D)
    diag(P) <- 1
    P
  }
  PC.mat <- partial_cor(K.mat)
  v.names <- names(X)
  dimnames(S.mat) <- dimnames(K.mat) <- dimnames(PC.mat) <- list(v.names, v.names)
  edge_idx <- lower.tri(PC.mat)
  r_hat <- pmax(-1 + 1e-12, pmin(1 - 1e-12, PC.mat[edge_idx]))
  z_scale <- sqrt(n - p - 1)
  z_hat <- z_scale * atanh(r_hat)

  groups <- split(seq_len(n), as.character(dat[[cluster.id]]))
  n_groups <- length(groups)
  n_draw <- as.integer(round(n_groups * cluster.sample.ratio))
  if (n_draw < 2L) stop("At least two clusters must be sampled per replicate.")
  z_boot <- matrix(NA_real_, nrow = boot.size, ncol = length(r_hat))
  for (b in seq_len(boot.size)) {
    selected <- sample.int(n_groups, size = n_draw, replace = replace)
    ix <- unlist(groups[selected], use.names = FALSE)
    Xb <- X[ix, , drop = FALSE]
    if (nrow(Xb) <= p + 1L) next
    Kb <- tryCatch(solve(stats::cov(Xb)), error = function(e) NULL)
    if (is.null(Kb)) next
    rb <- partial_cor(Kb)[edge_idx]
    rb <- pmax(-1 + 1e-12, pmin(1 - 1e-12, rb))
    z_boot[b, ] <- sqrt(nrow(Xb) - p - 1) * atanh(rb)
  }
  valid <- stats::complete.cases(z_boot)
  n_valid <- sum(valid)
  if (n_valid < 2L) stop("Too few valid bootstrap replicates; check rank and cluster size.")
  if (n_valid < boot.size) warning(boot.size - n_valid,
                                  " bootstrap replicates were singular or too small.")
  z_sd <- apply(z_boot[valid, , drop = FALSE], 2, stats::sd)
  if (any(!is.finite(z_sd) | z_sd <= 0))
    stop("Bootstrap standard deviation is zero or nonfinite for an edge.")

  p_edges <- vapply(rho, function(r) {
    if (r == 0) {
      2 * stats::pnorm(-abs(z_hat) / z_sd)
    } else {
      z_rho <- atanh(r) * z_scale
      stats::pnorm((z_rho - abs(z_hat)) / z_sd) +
        stats::pnorm((-abs(z_hat) - z_rho) / z_sd)
    }
  }, numeric(length(r_hat)))
  p_edges <- matrix(p_edges, nrow = length(r_hat), ncol = length(rho))
  p_adj <- apply(p_edges, 2L, stats::p.adjust, method = "BY")
  p_adj <- matrix(p_adj, nrow = length(r_hat), ncol = length(rho))
  edges <- p_adj <= alpha
  num.edges <- colSums(edges)
  names(num.edges) <- as.character(rho)

  make_symmetric <- function(vals, diagonal) {
    M <- matrix(0, p, p, dimnames = list(v.names, v.names))
    M[edge_idx] <- vals
    M <- M + t(M)
    diag(M) <- diagonal
    M
  }
  adj.mat.rho <- lapply(seq_along(rho), function(j)
    make_symmetric(as.integer(edges[, j]), 1))
  pval.mat.rho <- lapply(seq_along(rho), function(j)
    make_symmetric(p_edges[, j], NA_real_))
  names(adj.mat.rho) <- names(pval.mat.rho) <- as.character(rho)

  list(rho = rho, num.edges = num.edges, num.nodes = p, u = u,
       p.cor.mat = PC.mat, adj.mat.rho = adj.mat.rho,
       pval.mat.rho = pval.mat.rho, S.mat = S.mat, K.mat = K.mat,
       bootstrap.sd = setNames(z_sd, paste0(row(PC.mat)[edge_idx], "_", col(PC.mat)[edge_idx])),
       valid.bootstraps = n_valid)
}
