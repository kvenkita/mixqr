## O5: Component-specific penalized variable selection in mixtures of QR. -------
## Penalized EM: the E-step and pi-update are inherited from the core; only the
## weighted check-loss M-step gains a SCAD / adaptive-LASSO / LASSO / MCP penalty
## (slopes only, intercept free). The quantile analogue of Khalili & Chen (2007)
## penalized finite mixtures of regressions; the inner penalized weighted-QR solve
## is rqPen (Sherwood, Li & Maidman 2025, RJ-2025-017). Lambda is tuned by a
## mixture BIC over a path; empty components are pruned.

#' Largest lambda that zeros all slopes (top of the regularisation path).
#' @keywords internal
mixqr_lambda_max <- function(X, y, tau) {
  Xs <- X[, -1, drop = FALSE]
  r <- y - stats::quantile(y, tau, names = FALSE)
  psi <- tau - (r < 0)
  lm <- max(abs(crossprod(Xs, psi))) / length(y)
  max(lm, 1e-3)
}

#' Penalized weighted-QR M-step for one component via rqPen (single lambda).
#' Returns a length-(p+1) coefficient vector (intercept first, unpenalised).
#' @keywords internal
penalized_rq <- function(X, y, tau, w, penalty, lambda, a = 3.7,
                         penalty_factor = NULL, beta_prev = NULL, gamma = 1) {
  Xs <- X[, -1, drop = FALSE]                # rqPen adds its own free intercept
  w <- pmax(w, 0)
  fallback <- if (!is.null(beta_prev)) beta_prev else rep(0, ncol(X))
  if (sum(w > 0) < ncol(X) + 1L) return(fallback)
  pen <- penalty; pf <- penalty_factor
  if (penalty == "aLASSO") {
    ## adaptive LASSO = LASSO with data-driven penalty factors from a
    ## responsibility-WEIGHTED unpenalised pilot (rqPen's own aLASSO ignores the
    ## weights when forming its ridge pilot and needs the >=2-lambda Huber path;
    ## this route is weight-correct and works with the single-lambda alg="br").
    bt <- tryCatch(weighted_rq(X, y, tau, w), error = function(e) NULL)
    if (is.null(bt)) return(fallback)
    aw <- 1 / (abs(bt[-1]) + 1e-6)^gamma
    pf <- if (is.null(pf)) aw else pf * aw
    pen <- "LASSO"
  }
  args <- list(x = Xs, y = y, tau = tau, penalty = pen, lambda = lambda,
               weights = w, alg = "br", a = a)
  if (!is.null(pf)) args$penalty.factor <- pf
  fit <- tryCatch(do.call(rqPen::rq.pen, args), error = function(e) NULL)
  if (is.null(fit)) return(fallback)
  cf <- tryCatch(as.numeric(stats::coef(fit)), error = function(e) NULL)
  if (is.null(cf) || length(cf) != ncol(X) || any(!is.finite(cf))) return(fallback)
  cf
}

#' Penalized M-step over all components -> (ncol(X) x m) coefficient matrix.
#' @keywords internal
mstep_beta_penalized <- function(p, X, y, tau, weights, beta_prev = NULL,
                                 penalty = "SCAD", lambda = 0.1, a = 3.7,
                                 penalty_factor = NULL, gamma = 1) {
  m <- ncol(p)
  beta <- matrix(0, nrow = ncol(X), ncol = m, dimnames = list(colnames(X), NULL))
  for (j in seq_len(m)) {
    bp <- if (!is.null(beta_prev)) beta_prev[, j] else NULL
    beta[, j] <- penalized_rq(X, y, tau, weights * p[, j], penalty, lambda, a,
                              penalty_factor, beta_prev = bp, gamma = gamma)
  }
  beta
}

#' Penalized engine at a fixed lambda (reuses ALD density, E-step, pi-update).
#' @keywords internal
penalized_engine_ctor <- function(tau, m, control, penalty, lambda,
                                  a = 3.7, penalty_factor = NULL, gamma = 1) {
  base <- ald_engine_ctor(tau, m, control)
  base$name <- "penalized"
  base$mstep_beta <- function(p, X, y, tau, weights, beta_prev = NULL)
    mstep_beta_penalized(p, X, y, tau, weights, beta_prev, penalty, lambda, a,
                         penalty_factor, gamma)
  ## npar counts only NON-ZERO coefficients (selection reduces the dof).
  base$npar <- function(state) {
    nz <- sum(abs(state$beta) > 1e-8)
    (state$m - 1L) + nz + state$m
  }
  base
}

#' Number of active (non-zero) slopes per component.
#' @keywords internal
active_slopes <- function(beta, tol = 1e-8) {
  lapply(seq_len(ncol(beta)), function(j) {
    s <- abs(beta[-1, j, drop = TRUE]) > tol
    rownames(beta)[-1][s]
  })
}

#' Fit a penalized (variable-selecting) mixture of quantile regressions
#'
#' Component-specific penalized variable selection for the [mixqr()] model: each
#' latent component gets its own sparse slope vector, a covariate active in one
#' quantile-regression cluster and dropped in another. The weighted check-loss
#' M-step gains a SCAD / adaptive-LASSO / LASSO / MCP penalty (intercept free);
#' the penalty strength `lambda` is selected by a mixture BIC over a path, and
#' components whose mixing weight falls below `pi_min` are pruned.
#'
#' @param formula,data,tau,m,nstart,control,weights As in [mixqr()].
#' @param penalty One of `"SCAD"` (default), `"aLASSO"`, `"LASSO"`, `"MCP"`.
#'   `"aLASSO"` is implemented as a LASSO with data-driven penalty factors
#'   `1 / |b_pilot|^gamma` from a responsibility-weighted unpenalised pilot.
#' @param alasso_gamma Adaptive-LASSO weight exponent (default `1`).
#' @param lambda Optional fixed penalty (skips selection). If `NULL`, a path of
#'   `nlambda` values is built and tuned by BIC.
#' @param nlambda Path length when `lambda` is `NULL`. Default `40`.
#' @param a SCAD/MCP concavity. Default `3.7`.
#' @param penalty_factor Optional length-`p` per-slope multipliers (`0` never
#'   penalises a covariate). `NULL` penalises all slopes equally.
#' @param pi_min Components with mixing weight below this are pruned. Default `0.02`.
#'
#' @return A `"mixqr"` object with an extra `$selection` slot (`active` covariates
#'   per component, chosen `lambda`, the BIC `path`, and `df`).
#'
#' @references Khalili, A. and Chen, J. (2007). Variable selection in finite
#'   mixture of regression models. \emph{JASA} 102, 1025--1038.
#'   Sherwood, B., Li, S. and Maidman, A. (2025). rqPen. \emph{R Journal}.
#' @examples
#' \donttest{
#' set.seed(1)
#' n <- 250; p <- 8; x <- matrix(rnorm(n * p), n)
#' colnames(x) <- paste0("x", 1:p)
#' z <- rbinom(n, 1, 0.5)
#' y <- ifelse(z == 0, 1 + 2 * x[, 1], -1 + 2 * x[, 2]) + rnorm(n)
#' d <- data.frame(y = y, x)
#' fit <- mixqr_pen(y ~ ., data = d, tau = 0.5, m = 2, penalty = "SCAD")
#' selectedVars(fit)
#' }
#' @export
mixqr_pen <- function(formula, data, tau = 0.5, m = 2L,
                      penalty = c("SCAD", "aLASSO", "LASSO", "MCP"),
                      lambda = NULL, nlambda = 40L, a = 3.7, alasso_gamma = 1,
                      penalty_factor = NULL, pi_min = 0.02,
                      nstart = 10L, control = mixqr_control(), weights = NULL) {
  if (!requireNamespace("rqPen", quietly = TRUE))
    stop("mixqr_pen() requires the 'rqPen' package.", call. = FALSE)
  penalty <- match.arg(penalty)
  m <- as.integer(m)
  if (tau <= 0 || tau >= 1) stop("`tau` must be in (0, 1).", call. = FALSE)
  if (!is.null(control$seed)) set.seed(control$seed)
  cl <- match.call()

  mfr <- mixqr_model_frame(formula, data, weights)
  X <- mfr$X; y <- mfr$y; w <- if (is.null(mfr$weights)) rep(1, length(y)) else mfr$weights
  n <- length(y)

  ## Pilot (unpenalised) fit -> warm-start responsibilities.
  pilot <- mixqr(formula, data, tau = tau, m = m, engine = "ald",
                 nstart = nstart, control = control, weights = weights)
  p0 <- pilot$posterior

  lam_grid <- if (!is.null(lambda)) sort(unique(lambda), decreasing = TRUE) else {
    lmax <- mixqr_lambda_max(X, y, tau)
    exp(seq(log(lmax), log(lmax * 1e-3), length.out = nlambda))
  }

  fit_at_lambda <- function(lam) {
    eng <- penalized_engine_ctor(tau, m, control, penalty, lam, a,
                                 penalty_factor, alasso_gamma)
    f <- tryCatch(mixqr_em(eng, X, y, tau, m, p0, "unequal", w, control),
                  error = function(e) NULL)
    if (is.null(f)) return(NULL)
    st <- f$state; rownames(st$beta) <- mfr$xnames
    ll <- eng$loglik(st, X, y, tau)
    npar <- eng$npar(st)
    list(state = st, posterior = f$posterior, loglik = ll, npar = npar,
         bic = -2 * ll + log(n) * npar, lambda = lam,
         converged = f$converged, iter = f$iter)
  }

  fits <- lapply(lam_grid, fit_at_lambda)
  ok <- !vapply(fits, is.null, logical(1))
  if (!any(ok)) stop("All penalized EM fits failed.", call. = FALSE)
  fits <- fits[ok]; lam_grid <- lam_grid[ok]
  bic <- vapply(fits, function(f) f$bic, numeric(1))
  best <- fits[[which.min(bic)]]

  ## Component pruning: drop vanishing components, renormalise.
  keep <- best$state$pi >= pi_min
  if (!all(keep) && sum(keep) >= 1L) {
    st <- best$state
    st$beta <- st$beta[, keep, drop = FALSE]
    st$pi <- st$pi[keep] / sum(st$pi[keep])
    st$density <- st$density[keep]
    st$m <- sum(keep); best$state <- st
    best$posterior <- normalize_rows(best$posterior[, keep, drop = FALSE])
    m <- st$m
  }

  st <- best$state; post <- best$posterior
  cls <- if (m == 1L) rep(1L, n) else max.col(post, ties.method = "first")
  fit_vals <- rowSums(X * t(st$beta)[cls, , drop = FALSE])
  active <- active_slopes(st$beta)

  out <- structure(list(
    call = cl, formula = formula, terms = mfr$terms,
    tau = tau, m = m, family = "quantile", engine = "penalized",
    error_density = "unequal",
    pi = st$pi, beta = st$beta,
    scale = vapply(st$density, function(d) d$sigma %||% NA_real_, numeric(1)),
    density = st$density,
    f0 = vapply(st$density, function(d) d$f0, numeric(1)),
    posterior = post, classification = cls,
    fitted = fit_vals, residuals = y - fit_vals,
    loglik = best$loglik, npar = best$npar,
    aic = -2 * best$loglik + 2 * best$npar,
    bic = best$bic,
    vcov = NULL, se = NULL, se_method = "none", se_conditional = NA,
    iter = best$iter, total_iter = best$iter, converged = best$converged,
    objective_path = NULL, nobs = n, xnames = mfr$xnames,
    x = X, y = y, weights = mfr$weights, control = control, hooks = NULL,
    selection = list(
      penalty = penalty, lambda = best$lambda, a = a,
      active = stats::setNames(active, paste0("comp", seq_len(m))),
      df = best$npar, pi_min = pi_min,
      path = data.frame(lambda = lam_grid, bic = bic,
                        df = vapply(fits, function(f) f$npar, numeric(1)))),
    diagnostics = list(overlap = overlap_diagnostic(post))
  ), class = c("mixqr_pen", "mixqr"))
  out
}

#' Active (selected) covariates per component of a penalized mixqr fit
#' @param object A [mixqr_pen()] fit.
#' @return A named list (one entry per component) of selected covariate names.
#' @export
selectedVars <- function(object) {
  if (is.null(object$selection))
    stop("not a penalized mixqr fit (no $selection).", call. = FALSE)
  object$selection$active
}
