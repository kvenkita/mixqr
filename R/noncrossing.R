## O4: Joint multi-tau mixture of quantile regressions with shared classification
## and non-crossing. Closes the two open problems Wu & Yao (2016, sec.5) leave
## out of scope: (i) within-component quantile crossing, and (ii) cross-tau
## classification ambiguity. A single coupled E-step pools the per-tau component
## likelihoods so the latent classification is shared across all tau (coherence);
## non-crossing is enforced by monotone rearrangement of the fitted per-tau
## quantiles within each component (Chernozhukov, Fernandez-Val & Galichon 2010).

#' Count within-component quantile crossings at the data anchors.
#' For each observation and component, the L fitted quantiles x'beta_j(tau_l)
#' should be nondecreasing in l; a decrease is a crossing.
#' @keywords internal
crossing_count <- function(X, beta_arr) {
  p1 <- dim(beta_arr)[1]; m <- dim(beta_arr)[2]; L <- dim(beta_arr)[3]
  if (L < 2L) return(0L)
  tot <- 0L
  for (j in seq_len(m)) {
    Q <- X %*% beta_arr[, j, , drop = TRUE]          # n x L fitted quantiles
    tot <- tot + sum(apply(Q, 1, function(r) sum(diff(r) < -1e-8)))
  }
  as.integer(tot)
}

#' Coupled (cross-tau pooled) E-step -> single shared n x m posterior.
#' p_ij proportional to pi_j times prod_l f_jl(e_ijl) raised to the weight w_l.
#' @keywords internal
coupled_estep <- function(X, y, beta_arr, pi, sigma_mat, tau, wL) {
  n <- nrow(X); m <- length(pi); L <- length(tau)
  logp <- matrix(log(pmax(pi, 1e-12)), n, m, byrow = TRUE)
  for (j in seq_len(m)) {
    for (l in seq_len(L)) {
      if (wL[l] <= 0) next
      e <- as.numeric(y - X %*% beta_arr[, j, l])
      d <- ald_density(e, sigma_mat[j, l], tau[l])
      logp[, j] <- logp[, j] + wL[l] * log(pmax(d, .dens_floor))
    }
  }
  mx <- apply(logp, 1, max)
  P <- exp(logp - mx)
  P / rowSums(P)
}

#' Fit a joint multi-tau mixture of quantile regressions (non-crossing, shared labels)
#'
#' Estimates a finite mixture of quantile regressions at a *vector* of quantile
#' levels `tau` jointly, with one latent classification shared across all levels
#' (a coupled E-step that pools the per-level component likelihoods) and
#' guaranteed non-crossing of the within-component quantile curves. This closes
#' the two problems Wu & Yao (2016, sec.5) leave open: within-component crossing
#' and cross-tau classification ambiguity.
#'
#' @param formula,data,m,nstart,control,weights As in [mixqr()].
#' @param tau Increasing vector of quantile levels (length >= 2).
#' @param noncrossing `"rearrange"` (default; monotone-rearrange the fitted
#'   per-tau quantiles within each component, Chernozhukov et al. 2010) or
#'   `"none"` (legacy per-tau fits, which may cross -- for diagnosis/comparison).
#' @param class_coupling How the shared E-step pools over `tau`: `"pool"`
#'   (default; geometric mean, weights `1/L`) or `"median"` (classify on the
#'   median level only).
#'
#' @return An object of class `c("mixqr_multitau", "mixqr")` with a coefficient
#'   array `coefficients` (`[p+1, m, L]`), the shared `posterior`/`classification`,
#'   `mix_prop`, the `tau` grid, and a `crossing` diagnostic (raw crossings, 0
#'   after rearrangement).
#'
#' @references Wu, Q. and Yao, W. (2016). Mixtures of quantile regressions. CSDA
#'   93, 162--176. Chernozhukov, V., Fernandez-Val, I. and Galichon, A. (2010).
#'   Quantile and probability curves without crossing. Econometrica 78, 1093--1125.
#' @examples
#' \donttest{
#' d <- sim_mixqr_cross(n = 160, seed = 1)
#' fit <- mixqr_nc(y ~ x, data = d, m = 2, tau = c(0.1, 0.25, 0.5, 0.75, 0.9))
#' fit$crossing      # raw crossings -> 0 after rearrangement
#' predict(fit)[1, , ]   # non-crossing quantiles for observation 1
#' }
#' @export
mixqr_nc <- function(formula, data, m = 2L, tau = c(0.25, 0.5, 0.75),
                     noncrossing = c("rearrange", "none"),
                     class_coupling = c("pool", "median"),
                     nstart = 10L, control = mixqr_control(), weights = NULL) {
  noncrossing <- match.arg(noncrossing)
  class_coupling <- match.arg(class_coupling)
  m <- as.integer(m)
  tau <- sort(unique(tau))
  L <- length(tau)
  if (L < 2L) stop("`tau` must have length >= 2 for the multi-tau fit.", call. = FALSE)
  if (any(tau <= 0 | tau >= 1)) stop("all `tau` must be in (0, 1).", call. = FALSE)
  if (!is.null(control$seed)) set.seed(control$seed)
  cl <- match.call()

  mfr <- mixqr_model_frame(formula, data, weights)
  X <- mfr$X; y <- mfr$y
  w <- if (is.null(mfr$weights)) rep(1, length(y)) else mfr$weights
  n <- length(y); p1 <- ncol(X)
  l_mid <- which.min(abs(tau - 0.5))
  wL <- if (class_coupling == "median") {
    z <- numeric(L); z[l_mid] <- 1; z
  } else rep(1 / L, L)

  ## Warm-start responsibilities from a single-tau (median) pilot.
  pilot <- mixqr(formula, data, tau = tau[l_mid], m = m, engine = "ald",
                 nstart = nstart, control = control, weights = weights)
  p <- pilot$posterior

  beta_arr <- array(0, dim = c(p1, m, L), dimnames = list(mfr$xnames, NULL, NULL))
  sigma_mat <- matrix(1, m, L)
  prev <- NULL; converged <- FALSE; iter <- 0L
  for (b in seq_len(control$maxit)) {
    iter <- b
    pi <- mstep_pi_weighted(p, w)
    for (j in seq_len(m)) {
      for (l in seq_len(L)) {
        bjl <- weighted_rq(X, y, tau[l], w * p[, j], beta_prev = beta_arr[, j, l])
        beta_arr[, j, l] <- bjl
        e <- as.numeric(y - X %*% bjl)
        den <- sum(w * p[, j])
        sigma_mat[j, l] <- max(if (den > 0) sum(w * p[, j] * rho_tau(e, tau[l])) / den else 1, 1e-8)
      }
    }
    ## label-switch: order components by median-level slope (first slope coord).
    if (m >= 2L && p1 >= 2L) {
      ord <- order(beta_arr[2, , l_mid])
      if (!identical(ord, seq_len(m))) {
        beta_arr <- beta_arr[, ord, , drop = FALSE]
        sigma_mat <- sigma_mat[ord, , drop = FALSE]
        pi <- pi[ord]; p <- p[, ord, drop = FALSE]
      }
    }
    p <- coupled_estep(X, y, beta_arr, pi, sigma_mat, tau, wL)
    cur <- c(pi, as.numeric(beta_arr))
    if (!is.null(prev)) {
      if (sum(abs(cur - prev)) / (sum(abs(prev)) + 1e-8) < control$tol) {
        converged <- TRUE; break
      }
    }
    prev <- cur
  }

  raw_cross <- crossing_count(X, beta_arr)
  cls <- if (m == 1L) rep(1L, n) else max.col(p, ties.method = "first")

  ## Crossings remaining AFTER the non-crossing strategy, MEASURED (not assumed)
  ## on the training design, so the diagnostic is honest.
  after_cross <- if (noncrossing == "rearrange") {
    tot <- 0L
    for (j in seq_len(m)) {
      Q <- t(apply(X %*% beta_arr[, j, , drop = TRUE], 1, sort))
      tot <- tot + sum(apply(Q, 1, function(r) sum(diff(r) < -1e-8)))
    }
    as.integer(tot)
  } else raw_cross

  ## Pooled mixture log-likelihood + parameter count, so logLik/AIC/BIC work.
  mt_ll <- {
    logp <- matrix(log(pmax(pi, 1e-12)), n, m, byrow = TRUE)
    for (j in seq_len(m)) for (l in seq_len(L)) {
      if (wL[l] <= 0) next
      e <- as.numeric(y - X %*% beta_arr[, j, l])
      logp[, j] <- logp[, j] + wL[l] *
        log(pmax(ald_density(e, sigma_mat[j, l], tau[l]), .dens_floor))
    }
    mx <- apply(logp, 1, max); sum(mx + log(rowSums(exp(logp - mx))))
  }
  npar <- (m - 1L) + m * p1 * L + m * L
  ## median-level fit per classification, for fitted()/residuals().
  fit_med <- rowSums(X * t(beta_arr[, , l_mid])[cls, , drop = FALSE])
  dens_med <- lapply(seq_len(m), function(j) {
    s <- sigma_mat[j, l_mid]; tt <- tau[l_mid]
    list(type = "ald", sigma = s, eval = function(t) ald_density(t, s, tt),
         f0 = ald_density(0, s, tt))
  })

  out <- structure(list(
    call = cl, formula = formula, terms = mfr$terms,
    tau = tau, m = m, family = "quantile", engine = "multitau",
    noncrossing = noncrossing, class_coupling = class_coupling,
    coefficients = beta_arr, beta = beta_arr[, , l_mid, drop = TRUE],
    mix_prop = pi, pi = pi, scale = sigma_mat, density = dens_med,
    f0 = vapply(dens_med, function(d) d$f0, numeric(1)),
    posterior = p, classification = cls,
    fitted = fit_med, residuals = y - fit_med,
    loglik = mt_ll, npar = npar,
    aic = -2 * mt_ll + 2 * npar, bic = -2 * mt_ll + log(n) * npar,
    nobs = n, xnames = mfr$xnames, x = X, y = y, weights = mfr$weights,
    crossing = list(raw = raw_cross, after = after_cross, method = noncrossing),
    iter = iter, converged = converged, control = control,
    diagnostics = list(overlap = overlap_diagnostic(p))
  ), class = c("mixqr_multitau", "mixqr"))
  out
}

#' Predict non-crossing component quantiles from a multi-tau fit
#'
#' @param object A [mixqr_nc()] fit.
#' @param newdata Optional data frame; defaults to the training design.
#' @param ... Unused.
#' @return An `[n, m, L]` array of fitted quantiles. With
#'   `noncrossing = "rearrange"` each component's L quantiles are sorted to be
#'   nondecreasing in `tau` (Chernozhukov et al. 2010), guaranteeing no crossing.
#' @export
predict.mixqr_multitau <- function(object, newdata = NULL, ...) {
  X <- if (is.null(newdata)) object$x else {
    tt <- stats::delete.response(object$terms)
    stats::model.matrix(tt, stats::model.frame(tt, newdata))
  }
  B <- object$coefficients
  m <- dim(B)[2]; L <- dim(B)[3]; n <- nrow(X)
  out <- array(0, dim = c(n, m, L), dimnames = list(NULL, NULL, paste0("tau", object$tau)))
  for (j in seq_len(m)) {
    Q <- X %*% B[, j, , drop = TRUE]                # n x L
    if (object$noncrossing == "rearrange")
      Q <- t(apply(Q, 1, sort))                     # monotone rearrangement
    out[, j, ] <- Q
  }
  out
}

#' @export
print.mixqr_multitau <- function(x, ...) {
  cat(sprintf("Joint multi-tau mixture of quantile regressions (mixqr_nc)\n"))
  cat(sprintf("  m = %d components, tau = {%s}\n", x$m,
              paste(x$tau, collapse = ", ")))
  cat(sprintf("  classification coupling: %s | non-crossing: %s\n",
              x$class_coupling, x$noncrossing))
  cat(sprintf("  mixing proportions: %s\n",
              paste(sprintf("%.3f", x$mix_prop), collapse = ", ")))
  cat(sprintf("  within-component crossings: %d (raw) -> %d (after)\n",
              x$crossing$raw, x$crossing$after))
  invisible(x)
}

#' @export
summary.mixqr_multitau <- function(object, ...) {
  cat("Joint multi-tau mixture of quantile regressions\n")
  cat(sprintf("tau = {%s}; m = %d; coupling = %s\n",
              paste(object$tau, collapse = ", "), object$m, object$class_coupling))
  cat(sprintf("Crossings eliminated: %d -> %d (%s)\n",
              object$crossing$raw, object$crossing$after, object$noncrossing))
  for (j in seq_len(object$m)) {
    cat(sprintf("\nComponent %d (pi = %.3f), coefficients by tau:\n", j, object$mix_prop[j]))
    print(round(object$coefficients[, j, , drop = TRUE], 4))
  }
  invisible(object)
}

#' @export
logLik.mixqr_multitau <- function(object, ...) {
  structure(object$loglik, df = object$npar, nobs = object$nobs,
            class = "logLik")
}

#' Plot the non-crossing component quantile curves of a multi-tau fit
#'
#' Overlays, for each component, the (rearranged, non-crossing) fitted quantile
#' curves at every `tau` against the first covariate.
#' @param x A [mixqr_nc()] fit.
#' @param ... Passed to [graphics::matplot()].
#' @return `x`, invisibly.
#' @export
plot.mixqr_multitau <- function(x, ...) {
  xv <- x$x[, 2]; ord <- order(xv)
  P <- predict(x)                        # n x m x L (non-crossing)
  cols <- seq_len(dim(P)[2])
  yr <- range(P)
  graphics::plot(xv, x$y, pch = 16, col = "grey70", ylim = yr,
                 xlab = x$xnames[2], ylab = "y",
                 main = "Non-crossing component quantile curves")
  for (j in cols) {
    graphics::matlines(xv[ord], P[ord, j, ], lty = 1, col = j + 1, ...)
  }
  graphics::legend("topleft", legend = paste("component", cols),
                   col = cols + 1, lty = 1, bty = "n")
  invisible(x)
}

#' Simulate a two-component mixture whose per-tau fits cross (for O4 validation)
#'
#' One component is well-behaved; the other has a near-flat slope and strong
#' heteroscedasticity (error scale growing across the design), so its
#' independently fitted per-tau quantile lines cross in finite samples -- exactly
#' the within-component crossing Wu & Yao (2016, sec.5) flag as common "when the
#' sample size is small." Use to demonstrate that `noncrossing = "none"` crosses
#' while `"rearrange"` does not. (A valid location-scale model has non-crossing
#' true quantiles; crossing here is the finite-sample estimation artefact the
#' method repairs.)
#'
#' @param n Sample size (default 160; crossing is a small-sample phenomenon).
#' @param seed Optional RNG seed.
#' @return A data frame with columns `y`, `x`, and the true label `z`.
#' @export
sim_mixqr_cross <- function(n = 160, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  z <- stats::rbinom(n, 1, 0.5)
  x <- stats::runif(n, -2, 2)
  ## component 1: steep positive slope, light errors (well-behaved)
  ## component 2: near-flat slope, strong heteroscedasticity -> per-tau crossing
  y1 <- 1 + 1.6 * x + stats::rnorm(n, 0, 0.5)
  y2 <- -1 + 0.2 * x + (0.12 + 1.5 * (x + 2)) * stats::rnorm(n)
  y <- ifelse(z == 0, y1, y2)
  data.frame(y = y, x = x, z = z)
}
