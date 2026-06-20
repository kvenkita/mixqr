## Main entry point. ----------------------------------------------------------

#' Fit a finite mixture of quantile regressions
#'
#' Estimates a finite mixture of tau-quantile regressions (clusterwise quantile
#' regression) at a single quantile level. Two engines are available: a fast
#' parametric asymmetric-Laplace mixture (`"ald"`, genuine likelihood and
#' AIC/BIC) and the kernel-density EM of Wu & Yao (2016) (`"kdEM"`, nonparametric
#' component error densities constrained to have their tau-th quantile = 0).
#'
#' @param formula A model formula `y ~ x1 + x2` (intercept implied).
#' @param data A data frame.
#' @param tau Quantile level in (0, 1). Default `0.5`.
#' @param m Number of mixture components (>= 1). Default `2`.
#' @param family Component-loss family: `"quantile"` (default; check loss, the
#'   Wu & Yao model), `"expectile"` (asymmetric least squares, Newey & Powell
#'   1987 -- a smooth, crossing-free location device), or `"mquantile"`
#'   (asymmetric Huber, Breckling & Chambers 1988 -- a robust expectile/quantile
#'   blend). A non-quantile family selects the matching engine.
#' @param engine `"ald"` (default) or `"kdEM"`, or the name of a custom engine
#'   registered via [register_mixqr_engine()] (e.g. `"expectile"`, `"mquantile"`).
#' @param error_density For `"kdEM"`: `"unequal"` (per-component densities,
#'   eq. 2.5) or `"equal"` (pooled density, eq. 2.8).
#' @param init Initialisation strategy: `"ald"` (default; ALD pre-fit seeds the
#'   kdEM engine), `"kmeans"`, `"random"`, or `"manual"`.
#' @param nstart Number of multi-start initialisations (the mixture likelihood
#'   is multimodal). Default `20`.
#' @param control A [mixqr_control()] list.
#' @param weights Optional prior observation weights.
#' @param manual_init Optional `n x m` responsibility matrix for `init = "manual"`.
#' @param variance Standard-error method: `"none"` (default), `"sparsity"`
#'   (eq. 3.3) or `"stochEM"` (Algorithm 3.1 multiple imputation).
#' @param vcontrol A [mixqr_vcontrol()] list for `variance = "stochEM"`.
#' @param ... Reserved for engine extensions; currently unused.
#'
#' @return An object of class `"mixqr"`.
#'
#' @references Wu, Q. and Yao, W. (2016). Mixtures of quantile regressions.
#'   \emph{CSDA} 93, 162--176.
#'
#' @section Bias under asymmetric errors (Wu & Yao sec.6):
#' The semiparametric (`kdEM`) estimator solves estimating equations whose score
#' `I(a <= 0) - tau` is not orthogonal to the nuisance tangent space of the
#' unknown error densities, so it can be BIASED when component error densities are
#' asymmetric and the clusters have imbalanced overlap (Wu & Yao 2016, sec.6,
#' Fig.6). Watch `fit$diagnostics$overlap` (responsibility entropy; larger = more
#' overlap = more bias risk) and cross-check against the parametric `ald` engine.
#' Well-separated clusters and (near-)symmetric errors are the safe regime.
#'
#' @section Standard errors:
#' Sparsity SEs (`variance = "sparsity"`, eq.3.3) are CONDITIONAL on the fitted
#' classification and understate uncertainty (they are flagged as such by
#' `summary()`). Use `variance = "stochEM"` (the stochastic-EM multiple-imputation
#' estimator, Algorithm 3.1) for inference; it propagates classification and
#' mixing uncertainty.
#'
#' @examples
#' set.seed(1)
#' d <- sim_mixqr2(n = 300)
#' fit <- mixqr(y ~ x, data = d, tau = 0.5, m = 2, engine = "ald", nstart = 10)
#' fit
#' coef(fit)
#'
#' @export
mixqr <- function(formula, data, tau = 0.5, m = 2L,
                  family = c("quantile", "expectile", "mquantile"),
                  engine = "ald", error_density = c("unequal", "equal"),
                  init = c("ald", "kmeans", "random", "manual"),
                  nstart = 20L, control = mixqr_control(), weights = NULL,
                  manual_init = NULL,
                  variance = c("none", "sparsity", "stochEM"),
                  vcontrol = mixqr_vcontrol(), ...) {
  cl <- match.call()
  family <- match.arg(family)
  engine <- engine[1]
  ## A non-quantile family selects the corresponding component-loss engine
  ## (O6: expectile / M-quantile via the engine registry).
  if (family != "quantile" && identical(engine, "ald")) engine <- family
  error_density <- match.arg(error_density)
  init <- match.arg(init)
  variance <- match.arg(variance)
  m <- as.integer(m)
  if (tau <= 0 || tau >= 1) stop("`tau` must be in (0, 1).", call. = FALSE)
  if (m < 1L) stop("`m` must be >= 1.", call. = FALSE)
  if (!is.null(control$seed)) set.seed(control$seed)

  mfr <- mixqr_model_frame(formula, data, weights)
  X <- mfr$X; y <- mfr$y; w <- mfr$weights
  if (qr(X)$rank < ncol(X)) {
    stop("design matrix is rank-deficient (collinear predictors or a constant ",
         "covariate); drop or combine the aliased columns.", call. = FALSE)
  }

  ## ---- engine construction (built-ins direct; custom via registry) ----
  build_engine <- function(name) {
    switch(name,
      ald  = ald_engine_ctor(tau, m, control),
      kdEM = kdem_engine_ctor(tau, m, control, variant = error_density),
      {
        ctor <- get_mixqr_engine(name)
        ctor(tau, m, control)
      })
  }
  engine_obj <- build_engine(engine)

  ## ---- multi-start fitting ----
  fit_multistart <- function(eng, seeds) {
    best <- NULL; total_iter <- 0L
    for (s in seeds) {
      f <- tryCatch(mixqr_em(eng, X, y, tau, m, s, error_density, w, control),
                    error = function(e) NULL)
      if (is.null(f)) next
      total_iter <- total_iter + f$iter
      if (is.null(best) || f$objective > best$objective) best <- f
    }
    if (is.null(best)) stop("All EM starts failed.", call. = FALSE)
    best$total_iter <- total_iter
    best
  }

  if (engine == "kdEM" && init == "ald") {
    ## ALD pre-fit, then seed kdEM with its posterior plus a few random starts.
    ald_eng <- ald_engine_ctor(tau, m, control)
    ald_seeds <- init_seeds(X, y, m, "ald", nstart, manual_init)
    ald_fit <- fit_multistart(ald_eng, ald_seeds)
    kd_seeds <- c(list(ald_fit$posterior),
                  init_seeds(X, y, m, "random", max(1L, min(5L, nstart))))
    best <- fit_multistart(engine_obj, kd_seeds)
  } else {
    seeds <- init_seeds(X, y, m, init, nstart, manual_init)
    best <- fit_multistart(engine_obj, seeds)
  }

  state <- best$state
  post  <- best$posterior
  rownames(state$beta) <- mfr$xnames

  if (m >= 2L) check_distinct_slopes(state$beta, control$distinct_tol)

  ## Component-collapse warning (R12): a vanishing mixing weight => unidentified.
  if (m >= 2L && min(state$pi) < max(0.01, 2 / length(y))) {
    warning(sprintf(paste0("a mixture component has collapsed (min pi = %.3g); ",
                           "the model may be over-componentised -- consider a ",
                           "smaller m or mixqr_select()."), min(state$pi)),
            call. = FALSE)
  }
  ## ALD EM monotonicity guard (R12): observed log-likelihood should not decrease.
  if (engine == "ald" && length(best$objective_path) > 1L) {
    dd <- diff(best$objective_path)
    if (any(dd < -1e-6 * (abs(best$objective) + 1))) {
      warning("ALD EM log-likelihood was non-monotone across iterations; ",
              "the solution may be a poor local optimum.", call. = FALSE)
    }
  }

  ## ---- classification / fitted / residuals ----
  cls <- if (m == 1L) rep(1L, length(y)) else max.col(post, ties.method = "first")
  fit_vals <- rowSums(X * t(state$beta)[cls, , drop = FALSE])
  resid <- y - fit_vals

  ## ---- likelihood / information criteria ----
  ll <- engine_obj$loglik(state, X, y, tau)
  npar <- engine_obj$npar(state)
  n <- length(y)
  aic <- if (is.finite(ll)) -2 * ll + 2 * npar else NA_real_
  bic <- if (is.finite(ll)) -2 * ll + log(n) * npar else NA_real_

  f0 <- vapply(state$density, function(d) d$f0, numeric(1))
  ## Component scale: reported for any parametric working density that carries a
  ## finite sigma (ALD, expectile, M-quantile); NULL for the nonparametric KDE.
  has_sigma <- !is.null(state$density[[1]]$sigma) &&
    is.finite(state$density[[1]]$sigma)
  scale_j <- if (has_sigma)
    vapply(state$density, function(d) d$sigma, numeric(1)) else NULL

  ## Constraint integrity (kdEM): flag components whose tau-quantile = 0 could
  ## not be enforced (genuinely one-sided residuals); ALD satisfies by design.
  cok <- vapply(state$density,
                function(d) is.null(d$constraint_ok) || isTRUE(d$constraint_ok),
                logical(1))
  if (!all(cok)) {
    warning(sprintf(paste0("constrained KDE: the tau-quantile = 0 constraint ",
                           "could not be enforced for component(s) %s ",
                           "(one-sided residuals); their error density is an ",
                           "unconstrained KDE. See fit$diagnostics$constraint."),
                    paste(which(!cok), collapse = ", ")), call. = FALSE)
  }

  out <- structure(list(
    call = cl, formula = formula, terms = mfr$terms,
    tau = tau, m = m, family = family, engine = engine,
    error_density = error_density,
    pi = state$pi,
    beta = state$beta,
    scale = scale_j,
    density = state$density,
    f0 = f0,
    posterior = post,
    classification = cls,
    fitted = fit_vals,
    residuals = resid,
    loglik = if (is.finite(ll)) ll else NA_real_,
    npar = npar, aic = aic, bic = bic,
    vcov = NULL, se = NULL, mi_fraction = NULL,
    se_method = "none", se_conditional = NA,
    iter = best$iter, total_iter = best$total_iter %||% best$iter,
    converged = best$converged,
    objective_path = best$objective_path,
    nobs = n,
    xnames = mfr$xnames,
    x = X, y = y, weights = w,
    control = control,
    hooks = engine_obj,
    diagnostics = list(
      crossing = NULL, class_stability = NULL,
      constraint = list(ok = all(cok), per_component = cok,
                        method = vapply(state$density,
                                        function(d) d$method %||% "ald",
                                        character(1))),
      overlap = overlap_diagnostic(post)
    )
  ), class = "mixqr")

  ## ---- variance ----
  ## The sparsity (eq.3.3) and stochastic-EM refits are derived for the check
  ## loss; they would return WRONG standard errors for an expectile / M-quantile
  ## (or other non-check-loss) engine. Refuse rather than silently mislead.
  if (variance != "none" && !engine %in% c("ald", "kdEM")) {
    warning(sprintf(paste0("variance = \"%s\" is only implemented for the ",
                           "quantile (check-loss) families; standard errors are ",
                           "not computed for engine \"%s\"."), variance, engine),
            call. = FALSE)
    variance <- "none"
  }
  if (variance == "sparsity") {
    v <- vcov_sparsity(out, X, w)
    out$vcov <- v$vcov; out$se <- v$se
    out$se_method <- "sparsity"; out$se_conditional <- TRUE
  } else if (variance == "stochEM") {
    v <- stoch_em(out, X, y, w, vcontrol)
    out$vcov <- v$vcov; out$se <- v$se; out$mi_fraction <- v$mi_fraction
    out$se_method <- "stochEM"; out$se_conditional <- FALSE
  }
  out
}
