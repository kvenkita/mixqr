## Weighted quantile-regression M-step (Wu & Yao 2016, eq. 2.4). --------------

#' Weighted quantile regression for one mixture component
#'
#' Solves `argmin_b sum_i w_i rho_tau(y_i - x_i' b)` via [quantreg::rq.wfit()].
#'
#' @param X Design matrix (with intercept column).
#' @param y Response vector.
#' @param tau Quantile level.
#' @param w Non-negative observation weights (the responsibilities `p[, j]`).
#' @param beta_prev Optional fallback coefficients if the solve fails.
#' @return A coefficient vector of length `ncol(X)`.
#'
#' @details Exported as part of the mixqr extension API: building blocks that
#'   companion packages (e.g. location-varying gating, non-crossing) reuse to
#'   build custom EM engines on the same component machinery.
#' @keywords internal
#' @export
weighted_rq <- function(X, y, tau, w, beta_prev = NULL) {
  ## Floor tiny weights to avoid degenerate solves; keep scale.
  w <- pmax(w, 0)
  if (sum(w > 0) < ncol(X) + 1L) {
    if (!is.null(beta_prev)) return(beta_prev)
  }
  fit <- tryCatch(
    quantreg::rq.wfit(x = X, y = y, tau = tau, weights = w, method = "br"),
    error = function(e) NULL
  )
  if (is.null(fit)) {
    fit <- tryCatch(
      quantreg::rq.wfit(x = X, y = y, tau = tau, weights = w, method = "fn"),
      error = function(e) NULL
    )
  }
  if (is.null(fit)) {
    if (!is.null(beta_prev)) return(beta_prev)
    stop("weighted_rq: quantile regression solve failed and no fallback given.",
         call. = FALSE)
  }
  cf <- fit$coefficients
  cf[!is.finite(cf)] <- if (!is.null(beta_prev)) beta_prev[!is.finite(cf)] else 0
  cf
}

#' Weighted-QR M-step over all components -> (ncol(X) x m) coefficient matrix.
#' @keywords internal
mstep_beta_qr <- function(p, X, y, tau, weights, beta_prev = NULL) {
  m <- ncol(p)
  beta <- matrix(0, nrow = ncol(X), ncol = m,
                 dimnames = list(colnames(X), NULL))
  for (j in seq_len(m)) {
    bp <- if (!is.null(beta_prev)) beta_prev[, j] else NULL
    beta[, j] <- weighted_rq(X, y, tau, weights * p[, j], beta_prev = bp)
  }
  beta
}
