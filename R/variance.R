## Variance / inference: sparsity SEs (eq. 3.3) and stochastic EM (Alg 3.1). ---
##
## NOTE on validity: the sparsity SEs (eq. 3.3) are CONDITIONAL on the fitted
## responsibilities/classification -- they treat cluster membership as known and
## therefore understate uncertainty (McLachlan & Peel 2000, ch.2). The stochastic
## EM estimator (Algorithm 3.1) reinjects the missing classification/mixing
## variance via multiple imputation and is the recommended method for inference.

#' Moore-Penrose-safe inverse via SVD, returning the numerical rank.
#' @keywords internal
safe_solve_rank <- function(A, tol = 1e-10) {
  s <- svd(A)
  d <- s$d
  thresh <- tol * max(d)
  rank <- sum(d > thresh)
  dinv <- ifelse(d > thresh, 1 / d, 0)
  list(inv = s$v %*% (dinv * t(s$u)), rank = rank, full = ncol(A))
}

#' @keywords internal
safe_solve <- function(A, tol = 1e-10) safe_solve_rank(A, tol)$inv

#' Nonparametric error density at 0 from (weighted) residuals.
#'
#' Wu & Yao (2016, p.166) read the sparsity `f(0)` off the kernel density
#' estimate. Using the KDE value -- rather than a parametric/ALD density -- is
#' essential for valid SEs when the true error density is non-ALD (e.g. bimodal),
#' where the ALD `f(0)` can badly understate the variance.
#' @keywords internal
f0_kde <- function(e, w, h = NULL) {
  if (sum(w) <= 0) return(1e-8)
  if (is.null(h)) h <- hp_bandwidth(e, w)
  wn <- w / sum(w)
  max(sum(wn * stats::dnorm(-e / h) / h), 1e-8)
}

#' Sparsity variance for one component (Koenker-Bassett / eq. 3.3).
#' `V(beta_j) = tau(1-tau)/f0^2 * solve(X' W X)`, W = diag(responsibility*weights).
#' @keywords internal
sparsity_beta_var <- function(X, wj, f0, tau, label = NULL) {
  G <- crossprod(X, wj * X)             # X' W X
  f0 <- max(f0, 1e-8)
  sr <- safe_solve_rank(G)
  if (sr$rank < sr$full && !is.null(label)) {
    warning(sprintf(paste0("sparsity SE: weighted design for %s is ",
                           "rank-deficient (rank %d < %d); standard errors are ",
                           "unreliable."), label, sr$rank, sr$full),
            call. = FALSE)
  }
  (tau * (1 - tau) / f0^2) * sr$inv
}

#' Parameter names for the stacked beta-by-component then `pi` (first m-1) vector.
#' @keywords internal
mixqr_par_names <- function(fit) {
  bn <- as.vector(outer(rownames(fit$beta), seq_len(fit$m),
                        function(a, b) paste0("comp", b, ":", a)))
  pn <- if (fit$m > 1L) paste0("pi", seq_len(fit$m - 1L)) else character(0)
  c(bn, pn)
}

#' Multinomial covariance block for `pi[1:m-1]`.
#' @keywords internal
pi_cov <- function(pi, n) {
  m <- length(pi)
  if (m < 2L) return(matrix(0, 0, 0))
  pim <- pi[seq_len(m - 1L)]
  (diag(pim, nrow = m - 1L) - tcrossprod(pim)) / n
}

#' Sparsity standard errors for a fitted mixqr object (eq. 3.3).
#'
#' Conditional on the fitted classification; under-supported components trigger a
#' warning. The chosen `variance = "stochEM"` is recommended for valid inference.
#' @keywords internal
vcov_sparsity <- function(fit, X, weights) {
  m <- fit$m; p1 <- nrow(fit$beta); tau <- fit$tau
  n_eff <- vapply(seq_len(m), function(j) sum(weights * fit$posterior[, j]),
                  numeric(1))
  under <- which(n_eff < (p1 + 1))
  if (length(under)) {
    warning(sprintf(paste0("sparsity SE: component(s) %s are under-supported ",
                           "(effective n < p+1); their standard errors are not ",
                           "trustworthy -- prefer variance = 'stochEM'."),
                    paste(under, collapse = ", ")), call. = FALSE)
  }
  e <- residual_matrix(X, fit$y, fit$beta)             # nonparametric f0 at 0
  blocks <- lapply(seq_len(m), function(j)
    sparsity_beta_var(X, weights * fit$posterior[, j],
                      f0_kde(e[, j], weights * fit$posterior[, j]), tau,
                      label = paste0("component ", j)))
  beta_dim <- m * p1
  V <- matrix(0, beta_dim, beta_dim)
  for (j in seq_len(m)) {
    idx <- ((j - 1L) * p1 + 1L):(j * p1)
    V[idx, idx] <- blocks[[j]]
  }
  if (m > 1L) {
    Vpi <- pi_cov(fit$pi, fit$nobs)
    full <- matrix(0, beta_dim + (m - 1L), beta_dim + (m - 1L))
    full[seq_len(beta_dim), seq_len(beta_dim)] <- V
    full[(beta_dim + 1L):nrow(full), (beta_dim + 1L):nrow(full)] <- Vpi
    V <- full
  }
  nm <- mixqr_par_names(fit)
  dimnames(V) <- list(nm, nm)
  list(vcov = V, se = stats::setNames(sqrt(pmax(diag(V), 0)), nm),
       n_eff = n_eff, conditional = TRUE)
}

#' Draw a valid mixing-probability vector ~ N(pi_hat, multinomial cov) (eq. 3.4).
#' Rejection-samples the first m-1 elements until a valid simplex point.
#' @keywords internal
draw_pi <- function(pi, n, maxtry = 200L) {
  m <- length(pi)
  if (m < 2L) return(1)
  Vpi <- pi_cov(pi, n)
  for (k in seq_len(maxtry)) {
    d <- mvrnorm_one(pi[seq_len(m - 1L)], Vpi)
    if (all(d > 0) && sum(d) < 1) return(c(d, 1 - sum(d)))
  }
  pi
}

#' Stochastic-EM multiple-imputation variance (Wu & Yao Algorithm 3.1).
#'
#' Faithful P-step: draws beta ~ N(beta_hat, V_beta), pi ~ rejection-sampled
#' normal (eq. 3.4), and the error density from a residual/case bootstrap, before
#' refreshing the responsibilities. `Var(theta) = V_W + (1 + 1/B) V_B`
#' (Little & Rubin 2002).
#' @keywords internal
stoch_em <- function(fit, X, y, weights, vcontrol = mixqr_vcontrol()) {
  if (!is.null(vcontrol$seed)) set.seed(vcontrol$seed)
  engine <- fit$hooks; tau <- fit$tau; m <- fit$m; p1 <- nrow(fit$beta)
  control <- fit$control
  state <- list(pi = fit$pi, beta = fit$beta, density = fit$density,
                tau = tau, m = m, error_density = fit$error_density)
  p <- fit$posterior
  n <- length(y)

  total <- vcontrol$burnin + vcontrol$B * vcontrol$thin
  keep <- (vcontrol$burnin + 1L):total
  keep <- keep[seq(1L, length(keep), by = vcontrol$thin)]

  theta_draws <- list(); vw_draws <- list()
  pack <- function(beta, pi) c(as.numeric(beta),
                               if (m > 1L) pi[seq_len(m - 1L)] else numeric(0))

  for (b in seq_len(total)) {
    ## I-step: impute labels Z_i ~ Multinom(1; p_i).
    Z <- matrix(0, n, m)
    cls <- apply(p, 1L, function(pr) sample.int(m, 1L, prob = pmax(pr, 0)))
    Z[cbind(seq_len(n), cls)] <- 1

    ## M-step on imputed labels (theta_hat^(b)); order components, keeping Z aligned.
    pi_hat <- mstep_pi_weighted(Z, weights)
    beta_hat <- mstep_beta_qr(Z, X, y, tau, weights, state$beta)
    dens_hat <- engine$update_density(Z, X, y, beta_hat, tau, control)
    ord <- order_components(beta_hat, control$label_order)
    beta_hat <- beta_hat[, ord, drop = FALSE]; Z <- Z[, ord, drop = FALSE]
    pi_hat <- pi_hat[ord]; dens_hat <- dens_hat[ord]
    new_state <- list(pi = pi_hat, beta = beta_hat, density = dens_hat,
                      tau = tau, m = m, error_density = fit$error_density)

    ## Within-imputation variance V_W^(b): sparsity per component with a
    ## nonparametric f0 (KDE at 0), plus the multinomial pi block.
    e_hat <- residual_matrix(X, y, beta_hat)
    Vw_beta <- matrix(0, m * p1, m * p1)
    for (j in seq_len(m)) {
      idx <- ((j - 1L) * p1 + 1L):(j * p1)
      f0j <- f0_kde(e_hat[, j], weights * Z[, j])
      Vw_beta[idx, idx] <- sparsity_beta_var(X, weights * Z[, j], f0j, tau)
    }
    if (m > 1L) {
      Vw <- matrix(0, m * p1 + (m - 1L), m * p1 + (m - 1L))
      Vw[seq_len(m * p1), seq_len(m * p1)] <- Vw_beta
      Vw[(m * p1 + 1L):nrow(Vw), (m * p1 + 1L):nrow(Vw)] <- pi_cov(new_state$pi, n)
    } else {
      Vw <- Vw_beta
    }

    ## P-step (eq. 3.4): draw beta, pi (rejection), and density (case bootstrap).
    beta_tilde <- new_state$beta
    for (j in seq_len(m)) {
      idx <- ((j - 1L) * p1 + 1L):(j * p1)
      beta_tilde[, j] <- mvrnorm_one(new_state$beta[, j], Vw[idx, idx, drop = FALSE])
    }
    pi_tilde <- draw_pi(new_state$pi, n)
    boot <- sample.int(n, n, replace = TRUE)
    dens_tilde <- engine$update_density(Z[boot, , drop = FALSE],
                                        X[boot, , drop = FALSE], y[boot],
                                        beta_tilde, tau, control)
    tilde_state <- relabel(list(pi = pi_tilde, beta = beta_tilde,
                                density = dens_tilde, tau = tau, m = m,
                                error_density = fit$error_density),
                           control$label_order)
    p <- engine$estep(tilde_state, X, y, tau, weights)

    if (b %in% keep) {
      theta_draws[[length(theta_draws) + 1L]] <- pack(new_state$beta, new_state$pi)
      vw_draws[[length(vw_draws) + 1L]] <- Vw
    }
  }

  B <- length(theta_draws)
  Theta <- do.call(rbind, theta_draws)
  V_B <- stats::cov(Theta)
  V_W <- Reduce(`+`, vw_draws) / B
  Var <- V_W + (1 + 1 / B) * V_B
  nm <- mixqr_par_names(fit)
  dimnames(Var) <- list(nm, nm)

  ## Missing-information fraction = tr((1+1/B)V_B) / tr(Var), bounded to [0,1].
  between <- (1 + 1 / B) * V_B
  mi <- sum(diag(between)) / max(sum(diag(Var)), .Machine$double.eps)
  mi <- min(max(mi, 0), 1)

  list(vcov = Var, se = stats::setNames(sqrt(pmax(diag(Var), 0)), nm),
       mi_fraction = mi, conditional = FALSE)
}

#' Single multivariate-normal draw via eigen-decomposition (no MASS).
#' @keywords internal
mvrnorm_one <- function(mu, Sigma) {
  k <- length(mu)
  ev <- eigen(Sigma, symmetric = TRUE)
  vals <- pmax(ev$values, 0)
  L <- ev$vectors %*% diag(sqrt(vals), k)
  as.numeric(mu + L %*% stats::rnorm(k))
}
