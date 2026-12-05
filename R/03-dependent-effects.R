
#' @title Handling Dependent Effect Sizes
#' @description Functions for multilevel and multivariate meta-analysis
#' @import lme4
#' @import Matrix
#' @importFrom stats vcov model.matrix residuals mad cor

#' @param cluster Not implemented: a non-NULL value stops with an error. A
#'   cluster-robust variance for a mixed model needs the model's own (GLS)
#'   bread and working covariance; use e.g. \code{clubSandwich::vcovCR()} on
#'   the returned \code{lmerMod}.
#' @export
meta_multilevel <- function(formula, data,
                           correlation = c("estimate", "CS", "AR1", "unstructured"),
                           robust = TRUE,
                           cluster = NULL) {

  correlation <- match.arg(correlation)
  if(!is.null(cluster)) {
    stop("meta_multilevel(cluster = ) is not implemented: a cluster-robust variance for a mixed model ",
         "needs its GLS bread and working covariance. Fit without 'cluster' and use ",
         "clubSandwich::vcovCR() on the returned model.", call. = FALSE)
  }

  # Parse formula to extract random effects
  # This is a simplified version
  if(robust) {
    model <- fit_robust_multilevel(formula, data, correlation)
  } else {
    model <- lme4::lmer(formula, data = data, REML = TRUE)
  }

  model
}

#' @export
fit_robust_multilevel <- function(formula, data, correlation) {
  # Simplified robust multilevel fitting
  # In practice, this would implement robust mixed models

  # For now, use lmer with robust weights
  initial_fit <- lme4::lmer(formula, data = data, REML = TRUE)

  # Calculate robust weights based on residuals
  resid <- residuals(initial_fit)
  weights <- 1 / (1 + abs(resid/mad(resid)))

  # Refit with weights
  robust_fit <- lme4::lmer(formula, data = data, weights = weights, REML = TRUE)

  robust_fit
}

#' Cluster-robust variance-covariance matrix (CR1 or CR2)
#'
#' Sandwich variance for a fitted (weighted) linear model with observations
#' grouped in clusters, using the model's own weights W (\code{weights(model)},
#' all 1 if none): bread M = (X'WX)^-1, meat sum_j X_j' W_j A_j e_j e_j' A_j' W_j X_j,
#' with e the raw residuals.
#'
#' \describe{
#'   \item{CR2}{Bell-McCaffrey / Pustejovsky-Tipton bias-reduced adjustment:
#'     A_j = D_j' G_j^(-1/2) D_j, where D_j = chol(Phi_j) and
#'     G_j = D_j [(I - H) Phi (I - H)']_jj D_j', H = X M X'W (so A_j is the
#'     inverse SYMMETRIC SQUARE ROOT of the residual-maker block when Phi = I,
#'     not its inverse). No further factor. Phi is the working (target)
#'     covariance, diagonal; default the identity, which is the target that
#'     \code{clubSandwich::vcovCR(type = "CR2")} uses for an \code{lm} fit,
#'     weighted or not. Agrees with clubSandwich 0.7.0 to 1e-8 (P71 tests).}
#'   \item{CR1}{A_j = I with the small-sample factor m/(m - p) (m clusters,
#'     p coefficients); this is clubSandwich's "CR1p" and robumeta's
#'     \code{small = FALSE} factor.}
#' }
#'
#' @param model A fitted model with \code{model.matrix()}, \code{residuals()}
#'   and \code{weights()} methods (e.g. \code{lm}).
#' @param cluster Vector of cluster identifiers, one per observation in the fit.
#' @param type "CR2" (default) or "CR1".
#' @param target Optional numeric vector: the diagonal of the CR2 target
#'   matrix Phi (default all 1). For example \code{ave(vi, cluster)} with
#'   inverse-variance user weights reproduces robumeta's CR2.
#' @return The p x p cluster-robust covariance matrix.
#' @export
cluster_robust_vcov <- function(model, cluster, type = c("CR2", "CR1"), target = NULL) {
  type <- match.arg(type)
  X <- as.matrix(model.matrix(model))
  n <- nrow(X)
  p <- ncol(X)
  if (length(cluster) != n) {
    stop("cluster must have one value per observation used in the fit (", n, "), not ", length(cluster))
  }
  if (anyNA(cluster)) stop("cluster must not contain missing values")
  clusters <- droplevels(as.factor(cluster))
  m <- nlevels(clusters)
  if (m < 2) stop("cluster-robust variance needs at least 2 clusters")

  w <- stats::weights(model)
  if (is.null(w)) w <- rep(1, n)
  w <- as.vector(w)
  if (length(w) != n || any(!is.finite(w)) || any(w <= 0)) {
    stop("model weights must be positive and finite, one per observation")
  }
  e <- as.vector(residuals(model))
  XW <- X * w                                  # rows of W X
  M <- solve(crossprod(X, XW))                 # (X'WX)^-1

  if (type == "CR2") {
    phi <- if (is.null(target)) rep(1, n) else as.vector(target)
    if (length(phi) != n || any(!is.finite(phi)) || any(phi <= 0)) {
      stop("target must be a positive vector with one value per observation")
    }
    # M X'W Phi W X M, needed for the diagonal blocks of (I - H) Phi (I - H)'
    MUWTWUM <- M %*% crossprod(XW, XW * phi) %*% M
  }

  meat <- matrix(0, p, p)
  for (j in levels(clusters)) {
    idx <- which(clusters == j)
    Xj <- X[idx, , drop = FALSE]
    XWj <- XW[idx, , drop = FALSE]
    ej <- e[idx]
    if (type == "CR2") {
      ph <- phi[idx]
      Hjj <- Xj %*% M %*% t(XWj)                # block (j, j) of H = X M X'W
      Cj <- diag(ph, length(idx)) - Hjj %*% diag(ph, length(idx)) - diag(ph, length(idx)) %*% t(Hjj) +
        Xj %*% MUWTWUM %*% t(Xj)                # [(I - H) Phi (I - H)']_jj
      Dj <- diag(sqrt(ph), length(idx))         # chol of the diagonal Phi_j
      Aj <- t(Dj) %*% sym_matrix_power(Dj %*% Cj %*% t(Dj), -1/2) %*% Dj
      uj <- t(XWj) %*% (Aj %*% ej)
    } else {
      uj <- t(XWj) %*% ej
    }
    meat <- meat + uj %*% t(uj)
  }

  vcov_robust <- M %*% meat %*% M
  if (type == "CR1") vcov_robust <- vcov_robust * m / (m - p)
  dimnames(vcov_robust) <- list(colnames(X), colnames(X))
  vcov_robust
}

# Power of a symmetric positive semi-definite matrix; eigenvalues <= 1e-12 are
# treated as 0 (generalised inverse), as clubSandwich does.
sym_matrix_power <- function(x, pw) {
  eig <- eigen(x, symmetric = TRUE)
  val <- ifelse(eig$values > 1e-12, eig$values^pw, 0)
  eig$vectors %*% (val * t(eig$vectors))
}

#' @export
working_correlation_matrix <- function(data, type = "CS", rho = NULL) {
  # Generate working correlation matrix
  
  n <- nrow(data)
  
  R <- switch(type,
    "CS" = {
      # Compound symmetry
      if(is.null(rho)) rho <- 0.5
      matrix(rho, n, n) + diag(1 - rho, n)
    },
    "AR1" = {
      # Autoregressive order 1
      if(is.null(rho)) rho <- 0.5
      R <- matrix(0, n, n)
      for(i in 1:n) {
        for(j in 1:n) {
          R[i,j] <- rho^abs(i-j)
        }
      }
      R
    },
    "unstructured" = {
      # Estimate from data
      cor(data)
    }
  )
  
  R
}

