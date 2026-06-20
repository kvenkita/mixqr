## Internal helpers shared across engines. ------------------------------------

#' Null-coalescing operator (defined for R < 4.4 compatibility).
#' @noRd
`%||%` <- function(a, b) if (is.null(a)) b else a

#' Responsibility-based cluster-overlap diagnostic (mean normalised entropy).
#'
#' Returns the mean over observations of the entropy of the responsibility row,
#' normalised by `log(m)`: 0 = perfectly separated (hard assignments), 1 =
#' maximal overlap (uniform responsibilities). Computed directly from the
#' E-step posteriors, so it does NOT depend on the stochastic-EM path
#' (addresses the Wu & Yao sec.6 overlap/imbalance concern).
#' @noRd
overlap_diagnostic <- function(p) {
  m <- ncol(p)
  if (m < 2L) return(0)
  pp <- pmax(p, 1e-12)
  H <- -rowSums(pp * log(pp))
  mean(H) / log(m)
}

#' Check loss (pinball) rho_tau(u) = u (tau - I(u < 0)).
#' @noRd
rho_tau <- function(u, tau) {
  u * (tau - (u < 0))
}

#' Asymmetric-Laplace density with tau-th quantile fixed at 0.
#' g(e) = tau (1 - tau) / sigma * exp(-rho_tau(e) / sigma).
#' @noRd
ald_density <- function(e, sigma, tau) {
  (tau * (1 - tau) / sigma) * exp(-rho_tau(e, tau) / sigma)
}

#' Weighted standard deviation (with weights summing to anything > 0).
#' @noRd
wsd <- function(x, w) {
  w <- w / sum(w)
  mu <- sum(w * x)
  v <- sum(w * (x - mu)^2)
  sqrt(max(v, .Machine$double.eps))
}

#' Tiny positive floor used to stabilise density ratios in the E-step.
#' @noRd
.dens_floor <- 1e-300

#' Row-normalise a non-negative responsibility matrix safely.
#' @noRd
normalize_rows <- function(p) {
  rs <- rowSums(p)
  rs[rs <= 0] <- 1
  p / rs
}

#' Build the design matrix and response from a formula/data, keeping terms.
#' @noRd
mixqr_model_frame <- function(formula, data, weights = NULL) {
  mf <- stats::model.frame(formula, data)
  tt <- attr(mf, "terms")
  y <- stats::model.response(mf)
  X <- stats::model.matrix(tt, mf)
  if (is.null(weights)) weights <- rep(1, length(y))
  list(y = as.numeric(y), X = X, terms = tt, weights = as.numeric(weights),
       xnames = colnames(X))
}

#' Residual matrix e_ij = y_i - x_i' beta_j  (n x m).
#' @noRd
residual_matrix <- function(X, y, beta) {
  y - X %*% beta
}
