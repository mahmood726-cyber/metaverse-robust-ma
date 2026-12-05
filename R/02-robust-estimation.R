
#' @title Comprehensive Robust Estimation Methods
#' @description Advanced robust estimators with contamination models
#' @import robustbase
#' @import MASS
#' @importFrom stats pnorm qnorm dnorm optim pchisq median mad quantile

#' Robust Meta-Analysis Estimation
#'
#' Fits a meta-analysis model with a Tukey-biweight M-estimator ("M", the
#' default), a DerSimonian-Laird-type estimator centred on the M-estimate
#' ("tau"), or the standard (non-robust) random-effects model with the
#' between-study variance estimated by restricted maximum likelihood ("REML")
#' or maximum likelihood ("ML"). Supports contamination models and optional
#' moderators for meta-regression.
#'
#' "REML" and "ML" solve the likelihood score equation for tau^2 and then
#' compute the estimate, standard error, Wald (normal) confidence interval
#' and p-value with that same tau^2; they agree with
#' \code{metafor::rma(method = "REML")} / \code{"ML"} (test = "z") to 1e-8.
#'
#' Methods "MM" and "S" are NOT implemented and stop with an error. Up to
#' commit 9146926 they returned, without moderators, the M-estimate (MM) and
#' the median of \code{yi} with a fixed-effect standard error (S), which are
#' not MM- or S-estimates (validation paper P71). They are kept as accepted
#' values only so that existing code gets a clear message.
#'
#' @param yi Numeric vector of effect sizes, or unquoted column name if data is provided.
#' @param vi Numeric vector of sampling variances, or unquoted column name.
#' @param data Optional data frame containing yi and vi.
#' @param mods Optional moderator matrix or formula for meta-regression.
#' @param method Character: estimation method, one of "M" (default), "tau",
#'   "REML", "ML". "MM" and "S" stop with a "not implemented" error.
#' @param contamination Character: contamination model, one of "none", "t-mixture", "slash", "box-cox".
#' @param weights Optional numeric vector of custom study weights (methods
#'   "M" and "tau" only; "REML" and "ML" use 1/(vi + tau^2) and refuse custom weights).
#' @param control Named list of control parameters (k, tol, maxiter, efficiency, df, lambda, init).
#' @param verbose Logical; if TRUE, print progress information.
#' @return An object of class \code{meta_robust}, a list containing:
#'   \item{estimate}{Pooled effect size estimate}
#'   \item{se}{Standard error of the estimate}
#'   \item{ci.lower, ci.upper}{95\% confidence interval bounds}
#'   \item{p_value}{Two-sided p-value for the null hypothesis of no effect}
#'   \item{weights}{Robust weights assigned to each study}
#'   \item{tau2, I2, H2}{Heterogeneity statistics (for tau/ML/REML methods)}
#'   \item{converged}{Logical; whether the algorithm converged}
#'   \item{method}{The estimation method used}
#'   \item{contamination}{The contamination model applied}
#' @examples
#' data <- simulate_meta_data(k = 30, theta = 0.5, tau2 = 0.1, seed = 42)
#' result <- meta_robust(data$yi, data$vi, method = "M")
#' print(result)
#' @export
meta_robust <- function(yi, vi, data = NULL,
                       mods = NULL,
                       method = c("M", "tau", "REML", "ML", "MM", "S"),
                       contamination = c("none", "t-mixture", "slash", "box-cox"),
                       weights = NULL,
                       control = list(),
                       verbose = FALSE) {
  
  # Argument matching
  method <- match.arg(method)
  contamination <- match.arg(contamination)
  
  # Extract data if provided
  if (!is.null(data)) {
    yi <- eval(substitute(yi), data, parent.frame())
    vi <- eval(substitute(vi), data, parent.frame())
    if(!is.null(substitute(mods))) {
      mods <- eval(substitute(mods), data, parent.frame())
    }
  }
  
  # Input validation
  check_inputs(yi, vi, mods, weights)
  if (method %in% c("MM", "S")) stop(not_implemented_message(method), call. = FALSE)
  if (method %in% c("REML", "ML") && !is.null(weights)) {
    stop("method = \"", method, "\" uses the weights 1/(vi + tau^2); custom weights are not supported for it",
         call. = FALSE)
  }

  # Setup control parameters
  con <- list(
    k = 4.685,           # Tukey biweight tuning
    tol = 1e-6,          # Convergence tolerance  
    maxiter = 1000,      # Maximum iterations
    efficiency = 0.95,   # MM-estimator efficiency
    df = 4,              # Degrees of freedom for t-mixture
    lambda = NULL,       # Box-Cox parameter
    init = "median"      # Initial estimate
  )
  con[names(control)] <- control
  
  n <- length(yi)
  wi <- if(!is.null(weights)) weights else 1/vi
  
  # Initial estimate
  init_val <- switch(con$init,
    "median" = median(yi),
    "weighted" = sum(wi * yi) / sum(wi),
    "trimmed" = mean(yi, trim = 0.1)
  )
  
  if(verbose) cat("Initial estimate:", init_val, "\n")
  
  # Choose main estimation method
  result <- switch(method,
    "M" = m_estimator(yi, vi, wi, mods, con, verbose),
    "tau" = tau_estimator(yi, vi, wi, mods, con, verbose),
    "ML" = ml_estimator(yi, vi, wi, mods, con, verbose),
    "REML" = reml_estimator(yi, vi, wi, mods, con, verbose)
  )
  
  # Apply contamination model if specified
  if (contamination != "none") {
    result <- apply_contamination_model(result, yi, vi, mods, 
                                       type = contamination, 
                                       control = con, 
                                       verbose = verbose)
  }
  
  # Add additional statistics
  result <- compute_statistics(result, yi, vi, wi, mods)
  
  # Add method information
  result$method <- method
  result$contamination <- contamination
  result$call <- match.call()
  
  class(result) <- c("meta_robust", "list")
  result
}

#' M-estimator with various psi functions
#'
#' Iteratively reweighted least squares M-estimator using Tukey's biweight
#' psi function for robust meta-analysis.
#'
#' @param yi Numeric vector of effect sizes.
#' @param vi Numeric vector of sampling variances.
#' @param wi Numeric vector of weights (typically 1/vi).
#' @param mods Optional matrix of moderators.
#' @param control List of control parameters (k, tol, maxiter).
#' @param verbose Logical; print progress information.
#' @return A list with estimate, se, vcov, fitted, residuals, weights, iterations, converged.
#' @export
m_estimator <- function(yi, vi, wi, mods = NULL, control = list(), verbose = FALSE) {
  
  n <- length(yi)
  
  # Design matrix
  if(!is.null(mods)) {
    if(!is.matrix(mods)) mods <- as.matrix(mods)
    X <- cbind(1, mods)
    p <- ncol(X)
  } else {
    X <- matrix(1, n, 1)
    p <- 1
  }
  
  # Initial estimate. A non-robust weighted-least-squares start is pulled toward
  # extreme outliers and can leave the IRLS at a non-robust fixed point, so use
  # a robust starting value: an explicit control$init (e.g. the S-estimate in MM
  # estimation) when supplied and numeric, otherwise the (weighted) median for
  # the intercept and WLS for any moderator slopes.
  W <- beta_old <- NULL
  if(!is.null(control$init) && is.numeric(control$init) &&
     length(control$init) == p && all(is.finite(control$init))) {
    beta_old <- matrix(control$init, ncol = 1)
  } else {
    W <- diag(wi)
    beta_wls <- solve(t(X) %*% W %*% X) %*% t(X) %*% W %*% yi
    beta_old <- beta_wls
    beta_old[1] <- median(yi)  # robust intercept start
  }
  # Default to the initial estimate so beta_new is always defined even if the
  # loop breaks on iteration 1 (e.g. singular reweighting matrix).
  beta_new <- beta_old

  # Iteratively reweighted least squares
  for(iter in 1:control$maxiter) {
    
    # Fitted values and residuals
    fitted <- as.vector(X %*% beta_old)  # Ensure vector
    resid <- yi - fitted
    
    # Standardized residuals
    ri <- resid / sqrt(vi)
    
    # Robust weights (Tukey biweight)
    w_rob <- psi_tukey(ri, control$k) / ri
    w_rob[is.nan(w_rob) | is.infinite(w_rob)] <- 1
    
    # Combined weights - ensure proper dimensions
    w_combined <- wi * w_rob
    
    # Update estimate - use weighted least squares formula
    XtW <- t(X * w_combined)  # Efficient computation of t(X) %*% W
    XtWX <- XtW %*% X
    XtWy <- as.vector(XtW %*% yi)
    
    # Check if XtWX is singular
    if(rcond(XtWX) < .Machine$double.eps) {
      warning("Singular matrix in iteration ", iter)
      break
    }
    
    beta_new <- solve(XtWX, XtWy)
    
    # Check convergence
    if(max(abs(beta_new - beta_old)) < control$tol) {
      if(verbose) cat("M-estimator converged in", iter, "iterations\n")
      break
    }
    
    beta_old <- beta_new
  }
  
  # Calculate robust covariance matrix
  V <- robust_vcov(X, resid, vi, w_rob, type = "HC3")
  se <- sqrt(diag(V))
  
  # Prepare output
  list(
    coefficients = as.vector(beta_new),
    estimate = beta_new[1],
    se = se[1],
    vcov = V,
    fitted = as.vector(X %*% beta_new),
    residuals = resid,
    weights = w_rob,
    iterations = iter,
    converged = (iter < control$maxiter)
  )
}

#' MM- and S-estimators: not implemented
#'
#' These functions stop with an error. At commit 9146926, without moderators,
#' \code{s_estimator()} returned the median of \code{yi} with the fixed-effect
#' standard error \code{sqrt(1/sum(wi))}, and \code{mm_estimator()} started the
#' M-estimator from that median with the M-estimator's own tuning constant, so
#' its result was identical to the M-estimate in every dataset of the P71
#' validation (17 of 17). Neither is the MM- or S-estimator the documentation
#' named (50\% breakdown point, MM = S start + efficient M step), and no
#' independent reference implementation (e.g. robustbase) was available to
#' validate a corrected version, so they refuse rather than return a wrong
#' result under a correct name. Use \code{meta_robust(method = "M")}.
#'
#' @param yi Numeric vector of effect sizes.
#' @param vi Numeric vector of sampling variances.
#' @param wi Numeric vector of weights.
#' @param mods Optional matrix of moderators.
#' @param control List of control parameters.
#' @param verbose Logical; ignored.
#' @return Does not return; always an error.
#' @export
mm_estimator <- function(yi, vi, wi, mods = NULL, control = list(), verbose = FALSE) {
  stop(not_implemented_message("MM"), call. = FALSE)
}

#' @rdname mm_estimator
#' @export
s_estimator <- function(yi, vi, wi, mods = NULL, control = list(), verbose = FALSE) {
  stop(not_implemented_message("S"), call. = FALSE)
}

not_implemented_message <- function(method) {
  what <- switch(method,
    "MM" = "it returned the M-estimate (its S step was the median and its tuning constant the M default)",
    "S" = "it returned the median of yi with a fixed-effect standard error")
  paste0("method = \"", method, "\" is not implemented: ", what, ", not an ", method,
         "-estimate (validation paper P71). Use method = \"M\" (Tukey biweight M-estimator), ",
         "\"REML\" or \"ML\", or a validated robust regression such as robustbase::lmrob().")
}

#' Tau-Squared Estimator with Multiple Methods
#'
#' Computes the between-study variance (tau-squared) using multiple methods
#' (DerSimonian-Laird, Paule-Mandel, REML, Empirical Bayes) based on
#' robustly centered residuals.
#'
#' @param yi Numeric vector of effect sizes.
#' @param vi Numeric vector of sampling variances.
#' @param wi Numeric vector of weights.
#' @param mods Optional matrix of moderators.
#' @param control List of control parameters. Use \code{tau_method} to select
#'   among "DL", "PM", "REML", "EB".
#' @param verbose Logical; print progress information.
#' @return A list with estimate, se, tau2, tau, tau2_methods, Q, I2, H2,
#'   prediction_interval.
#' @export
tau_estimator <- function(yi, vi, wi, mods = NULL, control = list(), verbose = FALSE) {
  
  n <- length(yi)
  
  # Get robust point estimate first
  m_est <- m_estimator(yi, vi, wi, mods, control, verbose = FALSE)
  theta_robust <- m_est$estimate
  
  # Q statistic with robust estimate
  Q_robust <- sum(wi * (yi - theta_robust)^2)
  
  # Multiple tau2 estimators
  tau2_methods <- list()
  
  # DerSimonian-Laird (robust version)
  c_dl <- sum(wi) - sum(wi^2) / sum(wi)
  tau2_methods$DL <- max(0, (Q_robust - (n - 1)) / c_dl)
  
  # Paule-Mandel estimator
  tau2_methods$PM <- tau2_pm(yi, vi)
  
  # REML estimator
  tau2_methods$REML <- tau2_reml(yi, vi)
  
  # Empirical Bayes
  tau2_methods$EB <- tau2_eb(yi, vi)
  
  # Choose primary estimate
  tau2 <- tau2_methods[[control$tau_method %||% "DL"]]
  
  # Standard error of pooled estimate with tau2
  vi_total <- vi + tau2
  wi_new <- 1 / vi_total
  theta_final <- sum(wi_new * yi) / sum(wi_new)
  se <- sqrt(1 / sum(wi_new))
  
  # Heterogeneity statistics
  I2 <- max(0, (Q_robust - (n - 1)) / Q_robust * 100)
  H2 <- Q_robust / (n - 1)
  
  # Prediction interval
  t_crit <- qt(0.975, n - 1)
  pi_lower <- theta_final - t_crit * sqrt(tau2 + se^2)
  pi_upper <- theta_final + t_crit * sqrt(tau2 + se^2)
  
  list(
    coefficients = theta_final,
    estimate = theta_final,
    se = se,
    tau2 = tau2,
    tau = sqrt(tau2),
    tau2_methods = tau2_methods,
    Q = Q_robust,
    Q_p = pchisq(Q_robust, df = n - 1, lower.tail = FALSE),
    I2 = I2,
    H2 = H2,
    prediction_interval = c(pi_lower, pi_upper),
    iterations = m_est$iterations,
    converged = m_est$converged
  )
}

#' Apply Contamination Model to Meta-Analysis Results
#'
#' Post-hoc application of a heavy-tailed contamination model to identify
#' and down-weight outlier studies.
#'
#' @param result A list containing initial meta-analysis results.
#' @param yi Numeric vector of effect sizes.
#' @param vi Numeric vector of sampling variances.
#' @param mods Optional moderator matrix.
#' @param type Character: one of "t-mixture", "slash", "box-cox".
#' @param control List of control parameters (df for t-mixture, lambda for box-cox).
#' @param verbose Logical; print progress.
#' @return The input result list augmented with contamination_fit, outlier_prob,
#'   and transformed_data.
#' @export
apply_contamination_model <- function(result, yi, vi, mods = NULL,
                                     type = "t-mixture", 
                                     control = list(), 
                                     verbose = FALSE) {
  
  if(verbose) cat("Applying", type, "contamination model...\n")
  
  contam_result <- switch(type,
    "t-mixture" = fit_t_mixture(yi, vi, df = control$df %||% 4, verbose),
    "slash" = fit_slash_mixture(yi, vi, verbose),
    "box-cox" = fit_boxcox_transform(yi, vi, lambda = control$lambda, verbose),
    result  # Return unchanged if "none"
  )
  
  # Merge contamination results
  result$contamination_fit <- contam_result
  result$outlier_prob <- contam_result$outlier_prob
  result$transformed_data <- contam_result$transformed
  
  result
}

#' t-mixture contamination model
fit_t_mixture <- function(yi, vi, df = 4, verbose = FALSE) {
  
  n <- length(yi)
  
  # EM algorithm for t-mixture
  # Initial values
  mu <- mean(yi)
  sigma2 <- var(yi)
  weights <- rep(1, n)
  
  for(iter in 1:100) {
    mu_old <- mu
    
    # E-step: compute weights
    for(i in 1:n) {
      weights[i] <- (df + 1) / (df + ((yi[i] - mu)^2) / (sigma2 + vi[i]))
    }
    
    # M-step: update parameters
    mu <- sum(weights * yi / (sigma2 + vi)) / sum(weights / (sigma2 + vi))
    sigma2 <- sum(weights * (yi - mu)^2) / n
    
    # Check convergence
    if(abs(mu - mu_old) < 1e-6) break
  }
  
  # Compute outlier probabilities. The t-mixture E-step weight can exceed 1 for
  # points near the centre, so clamp 1 - weight into the valid [0, 1] range.
  outlier_prob <- pmin(1, pmax(0, 1 - weights))

  list(
    estimate = mu,
    sigma2 = sigma2,
    df = df,
    weights = weights,
    outlier_prob = outlier_prob,
    iterations = iter
  )
}

#' Slash distribution mixture
fit_slash_mixture <- function(yi, vi, verbose = FALSE) {
  
  # Simplified slash distribution fitting
  # The slash distribution is t/U where U ~ Uniform(0,1)
  
  n <- length(yi)
  
  # Use robust location and scale
  location <- median(yi)
  scale <- mad(yi)
  
  # Compute weights based on slash density approximation
  weights <- numeric(n)
  for(i in 1:n) {
    z <- (yi[i] - location) / scale
    if(abs(z) < 1) {
      weights[i] <- 1
    } else {
      weights[i] <- 1 / abs(z)
    }
  }
  
  # Recompute estimate with weights
  estimate <- sum(weights * yi) / sum(weights)
  
  list(
    estimate = estimate,
    location = location,
    scale = scale,
    weights = weights,
    outlier_prob = 1 - weights
  )
}

#' Box-Cox transformation
fit_boxcox_transform <- function(yi, vi, lambda = NULL, verbose = FALSE) {
  
  # Shift data to be positive if necessary
  shift <- 0
  if(any(yi <= 0)) {
    shift <- abs(min(yi)) + 1
    yi_shifted <- yi + shift
  } else {
    yi_shifted <- yi
  }
  
  # Estimate lambda if not provided
  if(is.null(lambda)) {
    lambda <- optimize_boxcox_lambda(yi_shifted, vi)
  }
  
  # Apply transformation
  if(abs(lambda) < 0.001) {
    yi_transformed <- log(yi_shifted)
  } else {
    yi_transformed <- (yi_shifted^lambda - 1) / lambda
  }
  
  # Fit model on transformed scale
  wi <- 1/vi
  estimate_transformed <- sum(wi * yi_transformed) / sum(wi)
  
  # Back-transform
  if(abs(lambda) < 0.001) {
    estimate <- exp(estimate_transformed) - shift
  } else {
    estimate <- (lambda * estimate_transformed + 1)^(1/lambda) - shift
  }
  
  # Outlier probabilities from robustly standardised residuals on the
  # transformed scale (large absolute residuals are increasingly likely to be
  # outliers). Uses the same |z| > 1 down-weighting convention as the slash
  # model so the three contamination models are mutually comparable.
  loc <- median(yi_transformed)
  sc  <- mad(yi_transformed)
  if (!is.finite(sc) || sc <= 0) sc <- sd(yi_transformed)
  if (!is.finite(sc) || sc <= 0) sc <- 1
  z <- (yi_transformed - loc) / sc
  weights <- ifelse(abs(z) < 1, 1, 1 / abs(z))
  outlier_prob <- pmin(1, pmax(0, 1 - weights))

  list(
    estimate = estimate,
    lambda = lambda,
    shift = shift,
    transformed = yi_transformed,
    outlier_prob = outlier_prob
  )
}

#' Optimize Box-Cox lambda parameter
optimize_boxcox_lambda <- function(yi, vi) {
  
  loglik <- function(lambda) {
    if(abs(lambda) < 0.001) {
      yt <- log(yi)
    } else {
      yt <- (yi^lambda - 1) / lambda
    }
    
    wi <- 1/vi
    mu <- sum(wi * yt) / sum(wi)
    -sum(dnorm(yt, mu, sqrt(vi), log = TRUE)) - (lambda - 1) * sum(log(yi))
  }
  
  result <- optimize(loglik, interval = c(-2, 2))
  result$minimum
}

#' Additional tau-squared estimators
tau2_pm <- function(yi, vi) {
  # Paule-Mandel estimator
  Q <- function(tau2) {
    wi <- 1/(vi + tau2)
    theta <- sum(wi * yi) / sum(wi)
    sum(wi * (yi - theta)^2) - (length(yi) - 1)
  }
  
  if(Q(0) <= 0) return(0)
  
  result <- uniroot(Q, interval = c(0, var(yi)), extendInt = "yes")
  max(0, result$root)
}

tau2_reml <- function(yi, vi) {
  # REML estimate of tau^2 (intercept-only model): root of the REML score equation.
  tau2_lik(yi, vi, matrix(1, length(yi), 1), type = "REML")$tau2
}

tau2_eb <- function(yi, vi) {
  # Empirical Bayes estimator
  n <- length(yi)
  
  # Method of moments
  mu <- mean(yi)
  s2 <- var(yi)
  v_avg <- mean(vi)
  
  max(0, s2 - v_avg)
}

#' REML / ML estimate of tau^2 for the random-effects (meta-regression) model
#'
#' Solves the likelihood score equation for tau^2 on [0, Inf) by bracketing
#' and uniroot (tol 1e-15); tau^2 = 0 when the score at 0 is not positive.
#' ML score: sum(w^2 r^2) - sum(w); REML score: y'PPy - tr(P), with
#' w = 1/(vi + tau^2), r the weighted-least-squares residuals and
#' P = W - W X (X'WX)^-1 X'W.
#' @noRd
tau2_lik <- function(yi, vi, X, type = c("REML", "ML")) {
  type <- match.arg(type)
  score <- function(t2) {
    w <- 1 / (vi + t2)
    XtW <- t(X * w)
    M <- solve(XtW %*% X)
    r <- as.vector(yi - X %*% (M %*% (XtW %*% yi)))
    if (type == "ML") return(sum(w^2 * r^2) - sum(w))
    trP <- sum(w) - sum(diag(M %*% (XtW %*% (X * w))))
    sum((w * r)^2) - trP
  }
  if (!(score(0) > 0)) return(list(tau2 = 0, iterations = 0L))
  hi <- max(stats::var(yi), 1e-8)
  while (score(hi) > 0) hi <- hi * 2
  rt <- stats::uniroot(score, c(0, hi), tol = 1e-15, maxiter = 10000)
  list(tau2 = max(0, rt$root), iterations = rt$iter)
}

#' Random-effects model with tau^2 by maximum likelihood or REML
#'
#' Standard (non-robust) random-effects model / meta-regression. tau^2 is
#' estimated by ML or REML (\code{tau2_lik}); the coefficients, their
#' covariance, the estimate (intercept) and its SE are then computed with that
#' same tau^2 (weights 1/(vi + tau^2)). Agrees with
#' \code{metafor::rma(method = "ML"/"REML", test = "z")}. I2 and H2 follow
#' metafor (typical within-study variance (k - p)/tr(P0)); Q is the
#' fixed-effect residual heterogeneity statistic (metafor's QE).
#' @noRd
lik_estimator <- function(yi, vi, mods = NULL, type = c("REML", "ML")) {
  type <- match.arg(type)
  n <- length(yi)
  X <- if (is.null(mods)) matrix(1, n, 1) else cbind(1, as.matrix(mods))
  p <- ncol(X)
  if (n - p < 1) {
    stop("method = \"", type, "\" needs more studies than coefficients (k = ", n, ", coefficients = ", p, ")",
         call. = FALSE)
  }
  fit <- tau2_lik(yi, vi, X, type)
  tau2 <- fit$tau2
  w <- 1 / (vi + tau2)
  XtW <- t(X * w)
  V <- solve(XtW %*% X)
  beta <- as.vector(V %*% (XtW %*% yi))
  se_all <- sqrt(diag(V))
  # heterogeneity (fixed-effect weights)
  w0 <- 1 / vi
  XtW0 <- t(X * w0)
  M0 <- solve(XtW0 %*% X)
  r0 <- as.vector(yi - X %*% (M0 %*% (XtW0 %*% yi)))
  Q <- sum(w0 * r0^2)
  trP0 <- sum(w0) - sum(diag(M0 %*% (XtW0 %*% (X * w0))))
  s2 <- (n - p) / trP0
  # prediction interval for the intercept (t with k - p df, as for method "tau")
  t_crit <- stats::qt(0.975, n - p)
  pi_half <- t_crit * sqrt(tau2 + se_all[1]^2)
  list(
    coefficients = beta,
    estimate = beta[1],
    se = se_all[1],
    vcov = V,
    tau2 = tau2,
    tau = sqrt(tau2),
    Q = Q,
    Q_p = stats::pchisq(Q, df = n - p, lower.tail = FALSE),
    I2 = 100 * tau2 / (tau2 + s2),
    H2 = (tau2 + s2) / s2,
    prediction_interval = c(beta[1] - pi_half, beta[1] + pi_half),
    fitted = as.vector(X %*% beta),
    residuals = as.vector(yi - X %*% beta),
    iterations = fit$iterations,
    converged = TRUE
  )
}

#' ML and REML estimators (standard random-effects model; see lik_estimator)
ml_estimator <- function(yi, vi, wi, mods = NULL, control = list(), verbose = FALSE) {
  lik_estimator(yi, vi, mods, type = "ML")
}

reml_estimator <- function(yi, vi, wi, mods = NULL, control = list(), verbose = FALSE) {
  lik_estimator(yi, vi, mods, type = "REML")
}

#' Compute additional statistics
compute_statistics <- function(result, yi, vi, wi, mods = NULL) {
  
  n <- length(yi)
  
  # Confidence intervals
  z_crit <- qnorm(0.975)
  result$ci.lower <- result$estimate - z_crit * result$se
  result$ci.upper <- result$estimate + z_crit * result$se
  
  # P-value
  z_stat <- result$estimate / result$se
  result$p_value <- 2 * pnorm(-abs(z_stat))
  
  # Effect size measures
  result$z_value <- z_stat
  
  # Influence measures
  if(!is.null(result$weights)) {
    result$influential <- which(result$weights < 0.5)
  }
  
  result
}

#' Robust variance-covariance matrix
robust_vcov <- function(X, resid, vi, weights, type = "HC3") {
  
  n <- nrow(X)
  p <- ncol(X)
  
  # Hat matrix
  H <- X %*% solve(t(X) %*% X) %*% t(X)
  h <- diag(H)
  
  # Compute robust variance based on type
  if(type == "HC0") {
    # White standard errors
    meat <- t(X) %*% diag(resid^2 * weights) %*% X
  } else if(type == "HC1") {
    # With finite sample correction
    meat <- (n/(n-p)) * t(X) %*% diag(resid^2 * weights) %*% X
  } else if(type == "HC2") {
    # Weighted by leverage
    meat <- t(X) %*% diag(resid^2 / (1 - h) * weights) %*% X
  } else if(type == "HC3") {
    # Default - most conservative
    meat <- t(X) %*% diag(resid^2 / (1 - h)^2 * weights) %*% X
  }
  
  bread <- solve(t(X) %*% X)
  vcov <- bread %*% meat %*% bread
  
  vcov
}

#' Helper functions
psi_tukey <- function(x, k = 4.685) {
  x * (1 - (x/k)^2)^2 * (abs(x) <= k)
}

psi_huber <- function(x, k = 1.345) {
  pmin(pmax(-k, x), k)
}

psi_hampel <- function(x, a = 2, b = 4, c = 8) {
  ifelse(abs(x) <= a, x,
         ifelse(abs(x) <= b, a * sign(x),
                ifelse(abs(x) <= c, a * sign(x) * (c - abs(x))/(c - b), 0)))
}

tuning_constant <- function(efficiency) {
  # Tukey biweight tuning constants for given efficiency
  if(efficiency >= 0.95) return(4.685)
  if(efficiency >= 0.90) return(4.0)
  if(efficiency >= 0.85) return(3.5)
  if(efficiency >= 0.80) return(3.0)
  return(2.5)
}

check_inputs <- function(yi, vi, mods = NULL, weights = NULL) {
  
  if(length(yi) != length(vi)) {
    stop("yi and vi must have the same length")
  }

  if(anyNA(yi) || anyNA(vi)) {
    stop("yi and vi must not contain missing values (NA): ", sum(is.na(yi) | is.na(vi)),
         " of ", length(yi), " studies have a missing effect or variance; remove them first")
  }
  
  if(any(vi <= 0, na.rm = TRUE)) {
    stop("All variances must be positive")
  }
  
  if(!is.null(mods)) {
    if(is.vector(mods)) mods <- as.matrix(mods)
    if(nrow(mods) != length(yi)) {
      stop("Number of moderator rows must equal length of yi")
    }
  }
  
  if(!is.null(weights)) {
    if(length(weights) != length(yi)) {
      stop("weights must have the same length as yi")
    }
    if(any(weights < 0, na.rm = TRUE)) {
      stop("All weights must be non-negative")
    }
  }
  
  invisible(TRUE)
}

#' Null coalescing operator
`%||%` <- function(x, y) if(is.null(x)) y else x

#' @export
print.meta_robust <- function(x, digits = 3, ...) {
  cat("\nRobust Meta-Analysis Results\n")
  cat("Method:", x$method, "\n")
  if(x$contamination != "none") {
    cat("Contamination model:", x$contamination, "\n")
  }
  cat("\nEstimate:", round(x$estimate, digits), "\n")
  cat("Std. Error:", round(x$se, digits), "\n")
  cat("95% CI: [", round(x$ci.lower, digits), ", ", 
      round(x$ci.upper, digits), "]\n", sep = "")
  cat("p-value:", format.pval(x$p_value, digits = digits), "\n")
  
  if(!is.null(x$tau2)) {
    cat("\nHeterogeneity:\n")
    cat("  tau^2 =", round(x$tau2, digits + 1), "\n")
    cat("  I^2 =", round(x$I2, 1), "%\n")
  }
  
  invisible(x)
}

