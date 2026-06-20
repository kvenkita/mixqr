## Parametric asymmetric-Laplace (ALD) mixture engine -- fast default. --------
## Genuine mixture likelihood -> exact logLik / AIC / BIC.

#' Generic responsibility E-step from stored component densities.
#' p_ij = pi_j g_j(e_ij) / sum_l pi_l g_l(e_il).  (Wu & Yao eq. 2.2)
#' @keywords internal
estep_from_density <- function(state, X, y, tau, weights = NULL) {
  e <- residual_matrix(X, y, state$beta)
  m <- state$m
  num <- matrix(0, nrow = nrow(e), ncol = m)
  for (j in seq_len(m)) {
    num[, j] <- state$pi[j] * pmax(state$density[[j]]$eval(e[, j]), .dens_floor)
  }
  normalize_rows(num)
}

#' Weighted mixing-probability M-step (eq. 2.3).
#' @keywords internal
mstep_pi_weighted <- function(p, weights = NULL) {
  if (is.null(weights)) return(colMeans(p))
  as.numeric(colSums(weights * p) / sum(weights))
}

#' Construct the ALD engine.
#' @param tau Quantile level.
#' @param m Number of components.
#' @param control A [mixqr_control()] list (unused; kept for signature parity).
#' @return A `mixqr_engine` list of closures.
#' @keywords internal
ald_engine_ctor <- function(tau, m, control = mixqr_control()) {
  list(
    name = "ald",
    estep = estep_from_density,
    mstep_pi = mstep_pi_weighted,
    mstep_beta = mstep_beta_qr,
    update_density = function(p, X, y, beta, tau, control) {
      e <- residual_matrix(X, y, beta)
      lapply(seq_len(ncol(p)), function(j) {
        num <- sum(p[, j] * rho_tau(e[, j], tau))
        den <- sum(p[, j])
        sigma <- if (den > 0) num / den else 1
        sigma <- max(sigma, 1e-8)
        local({
          s <- sigma; tt <- tau
          list(type = "ald", sigma = s, h = NA_real_,
               eval = function(t) ald_density(t, s, tt),
               f0 = ald_density(0, s, tt))
        })
      })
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
      p1 <- nrow(state$beta)        # coefficients per component (incl. intercept)
      (state$m - 1L) + state$m * p1 + state$m   # pi (m-1) + beta + sigma
    }
  )
}

#' Initial densities for the ALD engine given responsibilities (for iteration 0).
#' @keywords internal
ald_init_density <- function(p, X, y, beta, tau) {
  ald_engine_ctor(tau, ncol(p))$update_density(p, X, y, beta, tau, NULL)
}
