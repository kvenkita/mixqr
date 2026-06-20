## Wu & Yao (2016) kernel-density EM engine (Algorithm 2.1) -- faithful core. --

#' Construct the kdEM (Wu & Yao) engine.
#'
#' @param tau Quantile level.
#' @param m Number of components.
#' @param control A [mixqr_control()] list.
#' @param variant `"unequal"` (per-component g_j, eq. 2.5) or `"equal"`
#'   (pooled g, eq. 2.8).
#' @return A `mixqr_engine` list of closures.
#' @keywords internal
kdem_engine_ctor <- function(tau, m, control = mixqr_control(),
                             variant = c("unequal", "equal")) {
  variant <- match.arg(variant)
  list(
    name = "kdEM",
    estep = estep_from_density,
    mstep_pi = mstep_pi_weighted,
    mstep_beta = mstep_beta_qr,
    update_density = function(p, X, y, beta, tau, control) {
      e <- residual_matrix(X, y, beta)
      constrained_kde(e, p, tau, variant = variant, control = control)
    },
    ## No global likelihood for the semiparametric model (Wu & Yao p.164).
    loglik = function(state, X, y, tau) NA_real_,
    npar = function(state) {
      p1 <- nrow(state$beta)
      (state$m - 1L) + state$m * p1      # pi + beta; densities are nonparametric
    }
  )
}

#' Total weighted check loss -- kdEM objective surrogate for root selection.
#' `sum_ij p_ij rho_tau(e_ij)` (Wu & Yao have no likelihood; DESIGN sec. 2.4).
#' @keywords internal
kdem_objective <- function(state, X, y, tau, p) {
  e <- residual_matrix(X, y, state$beta)
  sum(p * rho_tau(e, tau))
}
