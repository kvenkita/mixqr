## M-quantile mixture engine (asymmetric Huber; Breckling & Chambers 1988). -----
## A component is a theta-M-quantile regression: an asymmetric Huber loss with
## cutoff c that interpolates between the quantile (c -> 0) and the expectile
## (c -> infinity). Restores partial robustness relative to the expectile while
## remaining smooth. Default c = 1.345 (Huber 95%-efficiency constant).

#' Asymmetric Huber rho with cutoff k = c * sigma.
#' @keywords internal
huber_rho <- function(u, k) {
  au <- abs(u)
  ifelse(au <= k, 0.5 * u^2, k * au - 0.5 * k^2)
}

#' Weighted asymmetric-Huber fit for one component (IRLS).
#' @keywords internal
weighted_mquantile <- function(X, y, tau, w, cc = 1.345, beta_prev = NULL,
                               maxit = 100L, tol = 1e-8) {
  p1 <- ncol(X)
  beta <- if (!is.null(beta_prev)) beta_prev else
    weighted_expectile_ls(X, y, tau, w)
  for (it in seq_len(maxit)) {
    e <- as.numeric(y - X %*% beta)
    den <- sum(w)
    sigma <- max(if (den > 0) sqrt(sum(w * e^2) / den) else 1, 1e-8)
    k <- cc * sigma
    hw <- ifelse(abs(e) <= k, 1, k / pmax(abs(e), 1e-12))  # Huber IRLS weight
    aw <- w * ifelse(e > 0, tau, 1 - tau) * hw
    XtW <- t(X * aw)
    beta_new <- tryCatch(as.numeric(solve(XtW %*% X + 1e-10 * diag(p1), XtW %*% y)),
                         error = function(err) beta)
    if (max(abs(beta_new - beta)) < tol * (max(abs(beta)) + 1e-8)) {
      beta <- beta_new; break
    }
    beta <- beta_new
  }
  beta
}

#' M-quantile M-step over all components.
#' @keywords internal
mstep_beta_mquantile <- function(p, X, y, tau, weights, beta_prev = NULL,
                                 cc = 1.345) {
  m <- ncol(p)
  beta <- matrix(0, nrow = ncol(X), ncol = m, dimnames = list(colnames(X), NULL))
  for (j in seq_len(m)) {
    bp <- if (!is.null(beta_prev)) beta_prev[, j] else NULL
    beta[, j] <- weighted_mquantile(X, y, tau, weights * p[, j], cc, beta_prev = bp)
  }
  beta
}

#' Numerically-normed asymmetric-Huber working density factory for one component.
#' Returns a list(eval, f0, sigma) given the residuals and responsibilities.
#' @keywords internal
mquantile_density_obj <- function(ej, pj, tau, cc) {
  den <- sum(pj); num <- sum(pj * ej^2)
  sigma <- max(if (den > 0) sqrt(num / den) else 1, 1e-8)
  k <- cc * sigma
  kern <- function(u) {
    aw <- ifelse(u > 0, tau, 1 - tau)
    exp(-aw * huber_rho(u, k) / sigma)
  }
  gg <- seq(-25 * sigma, 25 * sigma, length.out = 4001)
  Z <- sum(kern(gg)) * (gg[2] - gg[1])
  list(type = "mquantile", sigma = sigma, h = NA_real_,
       eval = function(t) kern(t) / Z, f0 = kern(0) / Z)
}

#' Construct the M-quantile engine. `control$mq_c` sets the cutoff (default 1.345).
#' @keywords internal
mquantile_engine_ctor <- function(tau, m, control = mixqr_control()) {
  cc <- if (!is.null(control$mq_c)) control$mq_c else 1.345
  list(
    name = "mquantile",
    estep = estep_from_density,
    mstep_pi = mstep_pi_weighted,
    mstep_beta = function(p, X, y, tau, weights, beta_prev = NULL)
      mstep_beta_mquantile(p, X, y, tau, weights, beta_prev, cc = cc),
    update_density = function(p, X, y, beta, tau, control) {
      e <- residual_matrix(X, y, beta)
      lapply(seq_len(ncol(p)), function(j) mquantile_density_obj(e[, j], p[, j], tau, cc))
    },
    loglik = function(state, X, y, tau) {
      e <- residual_matrix(X, y, state$beta)
      mix <- matrix(0, nrow = nrow(e), ncol = state$m)
      for (j in seq_len(state$m)) {
        mix[, j] <- state$pi[j] * state$density[[j]]$eval(e[, j])
      }
      sum(log(pmax(rowSums(mix), .dens_floor)))
    },
    npar = function(state) {
      p1 <- nrow(state$beta)
      (state$m - 1L) + state$m * p1 + state$m
    }
  )
}
