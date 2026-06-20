## Generic EM driver. Owns convergence, labelling, bookkeeping (DESIGN sec. 2.1)

#' Run one EM fit from a single initial responsibility matrix.
#'
#' @param engine A `mixqr_engine` (list of closures, frozen contract).
#' @param X,y Design matrix and response.
#' @param tau Quantile level.
#' @param m Number of components.
#' @param p_init Initial `n x m` responsibility matrix.
#' @param error_density `"unequal"` or `"equal"` (recorded in state).
#' @param weights Observation weights.
#' @param control A [mixqr_control()] list.
#' @return A list with `state`, `posterior`, `iter`, `converged`, `objective`,
#'   `objective_path`.
#' @keywords internal
mixqr_em <- function(engine, X, y, tau, m, p_init,
                     error_density = "unequal", weights = NULL,
                     control = mixqr_control()) {
  if (is.null(weights)) weights <- rep(1, length(y))
  p <- p_init
  state <- list(pi = NULL, beta = NULL, density = NULL, tau = tau, m = m,
                error_density = error_density)
  prev <- NULL
  converged <- FALSE
  obj_path <- numeric(0)
  b <- 0L
  for (b in seq_len(control$maxit)) {
    pi   <- engine$mstep_pi(p, weights)
    beta <- engine$mstep_beta(p, X, y, tau, weights, state$beta)
    dens <- engine$update_density(p, X, y, beta, tau, control)
    new_state <- list(pi = pi, beta = beta, density = dens, tau = tau,
                      m = m, error_density = error_density)
    new_state <- relabel(new_state, control$label_order)
    p <- engine$estep(new_state, X, y, tau, weights)

    cur <- c(new_state$pi, as.numeric(new_state$beta))
    obj_path <- c(obj_path, em_objective(engine, new_state, X, y, tau, p))
    if (!is.null(prev)) {
      delta <- sum(abs(cur - prev))
      denom <- if (control$reltol) sum(abs(prev)) + 1e-8 else 1
      if (control$trace) {
        message(sprintf("  iter %3d  delta=%.3e  obj=%.6g", b,
                        delta / denom, utils::tail(obj_path, 1)))
      }
      if (delta / denom < control$tol) {
        converged <- TRUE
        state <- new_state
        break
      }
    }
    prev <- cur
    state <- new_state
  }
  list(state = state, posterior = p, iter = b, converged = converged,
       objective = em_objective(engine, state, X, y, tau, p),
       objective_path = obj_path)
}

#' Objective used for multi-start root selection.
#' ALD: log-likelihood (maximise). kdEM: negative total weighted check loss
#' (so larger is always better).
#' @keywords internal
em_objective <- function(engine, state, X, y, tau, p) {
  ll <- engine$loglik(state, X, y, tau)
  if (is.finite(ll)) return(ll)
  -kdem_objective(state, X, y, tau, p)
}
