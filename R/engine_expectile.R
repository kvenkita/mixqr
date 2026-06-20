## Expectile mixture engine (asymmetric least squares; Newey & Powell 1987). ---
## A mixture component is a theta-expectile regression. Expectiles are a smooth
## (L2) location device: the component objective is strictly convex with a unique
## solution, and the fitted expectile is monotone in theta, so multiple expectile
## components fitted at a grid of theta levels cannot cross WITHIN a component
## (no constraint machinery needed -- cf. sub-project O4 for quantile components).

#' Asymmetric-normal working density with theta-expectile pinned at 0.
#' g(e) proportional to exp(-w_theta(e) e^2 / (2 sigma^2)), w_theta(e)=theta if e>0 else 1-theta.
#' @keywords internal
expectile_density <- function(e, sigma, tau) {
  aw <- ifelse(e > 0, tau, 1 - tau)
  cnorm <- 1 / (sigma * sqrt(pi / 2) * (1 / sqrt(tau) + 1 / sqrt(1 - tau)))
  cnorm * exp(-aw * e^2 / (2 * sigma^2))
}

#' Weighted asymmetric-least-squares fit for one component (IRLS).
#' Minimises sum_i w_i |theta - I(e_i<0)| (y_i - x_i'b)^2 (Newey-Powell eq. 1).
#' @keywords internal
weighted_expectile_ls <- function(X, y, tau, w, beta_prev = NULL,
                                  maxit = 100L, tol = 1e-8) {
  p1 <- ncol(X)
  beta <- if (!is.null(beta_prev)) beta_prev else {
    XtW <- t(X * w)
    as.numeric(tryCatch(solve(XtW %*% X + 1e-8 * diag(p1), XtW %*% y),
                        error = function(e) rep(0, p1)))
  }
  for (it in seq_len(maxit)) {
    e <- as.numeric(y - X %*% beta)
    aw <- w * ifelse(e > 0, tau, 1 - tau)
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

#' Expectile M-step over all components -> (ncol(X) x m) coefficient matrix.
#' @keywords internal
mstep_beta_expectile <- function(p, X, y, tau, weights, beta_prev = NULL) {
  m <- ncol(p)
  beta <- matrix(0, nrow = ncol(X), ncol = m, dimnames = list(colnames(X), NULL))
  for (j in seq_len(m)) {
    bp <- if (!is.null(beta_prev)) beta_prev[, j] else NULL
    beta[, j] <- weighted_expectile_ls(X, y, tau, weights * p[, j], beta_prev = bp)
  }
  beta
}

#' Construct the expectile engine (shares the mixqr EM driver and S3 surface).
#' @keywords internal
expectile_engine_ctor <- function(tau, m, control = mixqr_control()) {
  list(
    name = "expectile",
    estep = estep_from_density,
    mstep_pi = mstep_pi_weighted,
    mstep_beta = mstep_beta_expectile,
    update_density = function(p, X, y, beta, tau, control) {
      e <- residual_matrix(X, y, beta)
      lapply(seq_len(ncol(p)), function(j) {
        aw <- ifelse(e[, j] > 0, tau, 1 - tau)
        den <- sum(p[, j]); num <- sum(p[, j] * aw * e[, j]^2)
        sigma <- max(if (den > 0) sqrt(num / den) else 1, 1e-8)
        local({
          s <- sigma; tt <- tau
          list(type = "expectile", sigma = s, h = NA_real_,
               eval = function(t) expectile_density(t, s, tt),
               f0 = expectile_density(0, s, tt))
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
      p1 <- nrow(state$beta)
      (state$m - 1L) + state$m * p1 + state$m   # pi + beta + sigma
    }
  )
}
