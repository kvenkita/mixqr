## S3 methods. ----------------------------------------------------------------

#' @export
print.mixqr <- function(x, digits = 4, ...) {
  cat(sprintf("Mixture of quantile regressions (mixqr)\n"))
  cat(sprintf("  engine: %s%s   tau = %g   components m = %d   n = %d\n",
              x$engine,
              if (x$engine == "kdEM") paste0(" (", x$error_density, ")") else "",
              x$tau, x$m, x$nobs))
  cat(sprintf("  converged: %s in %d iterations\n",
              x$converged, x$iter))
  cat("\nMixing probabilities (pi):\n")
  pv <- x$pi; names(pv) <- paste0("comp", seq_len(x$m))
  print(round(pv, digits))
  cat("\nComponent coefficients (beta):\n")
  bb <- x$beta; colnames(bb) <- paste0("comp", seq_len(x$m))
  print(round(bb, digits))
  if (!is.na(x$loglik)) {
    cat(sprintf("\nlogLik = %.3f   AIC = %.2f   BIC = %.2f\n",
                x$loglik, x$aic, x$bic))
  } else {
    cat("\nlogLik: NA (semiparametric kdEM engine has no global likelihood)\n")
  }
  invisible(x)
}

#' Summarize a mixqr fit
#'
#' Prints, per component, the coefficient estimates with standard errors,
#' z-values and p-values (when a variance method was used), the mixing
#' probabilities, and the separability / overlap diagnostics. Sparsity standard
#' errors are flagged as classification-conditional.
#'
#' @param object A `"mixqr"` object.
#' @param ... Unused.
#' @return An object of class `"summary.mixqr"`.
#' @export
summary.mixqr <- function(object, ...) {
  m <- object$m; p1 <- nrow(object$beta)
  tab <- vector("list", m)
  has_se <- !is.null(object$se)
  for (j in seq_len(m)) {
    est <- object$beta[, j]
    if (has_se) {
      idx <- ((j - 1L) * p1 + 1L):(j * p1)
      se <- object$se[idx]
      z <- est / se
      pval <- 2 * stats::pnorm(-abs(z))
      tab[[j]] <- cbind(Estimate = est, `Std.Err` = se, `z value` = z,
                        `Pr(>|z|)` = pval)
    } else {
      tab[[j]] <- cbind(Estimate = est)
    }
    rownames(tab[[j]]) <- rownames(object$beta)
  }
  names(tab) <- paste0("comp", seq_len(m))
  structure(list(call = object$call, engine = object$engine, tau = object$tau,
                 m = m, nobs = object$nobs, coefficients = tab,
                 pi = object$pi, loglik = object$loglik, aic = object$aic,
                 bic = object$bic, mi_fraction = object$mi_fraction,
                 converged = object$converged, error_density = object$error_density,
                 se_method = object$se_method,
                 se_conditional = isTRUE(object$se_conditional),
                 overlap = object$diagnostics$overlap,
                 constraint_ok = isTRUE(object$diagnostics$constraint$ok)),
            class = "summary.mixqr")
}

#' @export
#' @noRd
print.summary.mixqr <- function(x, digits = 4, ...) {
  cat(sprintf("Mixture of quantile regressions (mixqr) -- summary\n"))
  cat(sprintf("  engine: %s   tau = %g   m = %d   n = %d\n",
              x$engine, x$tau, x$m, x$nobs))
  for (j in seq_len(x$m)) {
    cat(sprintf("\nComponent %d  (pi = %.4f):\n", j, x$pi[j]))
    stats::printCoefmat(x$coefficients[[j]], digits = digits,
                        has.Pvalue = ncol(x$coefficients[[j]]) >= 4)
  }
  if (!is.null(x$mi_fraction) && is.finite(x$mi_fraction)) {
    cat(sprintf("\nMissing-information fraction (separability): %.3f\n",
                x$mi_fraction))
  }
  if (!is.null(x$overlap)) {
    cat(sprintf("Responsibility overlap (0 = separated, 1 = overlapping): %.3f\n",
                x$overlap))
  }
  if (!is.null(x$se_method) && x$se_method == "sparsity") {
    cat(paste0("\nNote: sparsity SEs are CONDITIONAL on the fitted ",
               "classification and understate uncertainty;\n",
               "      use variance = 'stochEM' for inference.\n"))
  }
  if (!isTRUE(x$constraint_ok)) {
    cat(paste0("\nWarning: the tau-quantile = 0 constraint was not enforced for ",
               "some component(s).\n"))
  }
  if (!is.na(x$loglik)) {
    cat(sprintf("\nlogLik = %.3f (ALD working likelihood)   AIC = %.2f   BIC = %.2f\n",
                x$loglik, x$aic, x$bic))
  }
  invisible(x)
}

#' Component coefficients of a mixqr fit
#'
#' @param object A `"mixqr"` object.
#' @param include_pi If `TRUE`, return a list with both `beta` and the mixing
#'   probabilities `pi`.
#' @param ... Unused.
#' @return A `(p+1) x m` coefficient matrix (one column per component), or a list
#'   if `include_pi = TRUE`.
#' @export
coef.mixqr <- function(object, include_pi = FALSE, ...) {
  b <- object$beta
  colnames(b) <- paste0("comp", seq_len(object$m))
  if (include_pi) return(list(beta = b, pi = object$pi))
  b
}

#' Confidence intervals for a mixqr fit
#'
#' Wald intervals from the fitted standard errors. Requires `variance =
#' "sparsity"` or `"stochEM"`; `"stochEM"` is recommended (sparsity SEs are
#' classification-conditional and understate uncertainty).
#'
#' @param object A `"mixqr"` object.
#' @param parm Optional subset of parameter names.
#' @param level Confidence level. Default `0.95`.
#' @param ... Unused.
#' @return A matrix of lower/upper bounds.
#' @export
confint.mixqr <- function(object, parm, level = 0.95, ...) {
  if (is.null(object$se)) {
    stop("No standard errors. Refit with variance = 'sparsity' or 'stochEM'.",
         call. = FALSE)
  }
  nm <- mixqr_par_names(object)
  est <- c(as.numeric(object$beta),
           if (object$m > 1L) object$pi[seq_len(object$m - 1L)] else numeric(0))
  names(est) <- nm
  se <- object$se[nm]
  z <- stats::qnorm(1 - (1 - level) / 2)
  ci <- cbind(est - z * se, est + z * se)
  colnames(ci) <- paste0(format(100 * c((1 - level) / 2, 1 - (1 - level) / 2),
                                trim = TRUE), " %")
  rownames(ci) <- nm
  if (!missing(parm)) ci <- ci[parm, , drop = FALSE]
  ci
}

#' Variance-covariance matrix of a mixqr fit
#'
#' The estimated parameter covariance (requires a fitted variance method).
#' @param object A `"mixqr"` object.
#' @param ... Unused.
#' @return The variance-covariance matrix.
#' @export
vcov.mixqr <- function(object, ...) {
  if (is.null(object$vcov)) {
    stop("No variance was estimated. Refit with variance = 'sparsity' or 'stochEM'.",
         call. = FALSE)
  }
  object$vcov
}

#' Log-likelihood, AIC and BIC of a mixqr fit
#'
#' Available for the parametric ALD engine (a genuine working likelihood); `NA`
#' for the semiparametric kdEM engine, which has no global likelihood.
#'
#' @param object A `"mixqr"` object.
#' @param k The penalty per parameter for `AIC` (default 2).
#' @param ... Unused.
#' @return A `"logLik"` object (`logLik`) or a numeric criterion (`AIC`, `BIC`).
#' @export
logLik.mixqr <- function(object, ...) {
  val <- object$loglik
  structure(val, df = object$npar, nobs = object$nobs, class = "logLik")
}

#' @rdname logLik.mixqr
#' @export
AIC.mixqr <- function(object, ..., k = 2) {
  if (is.na(object$loglik)) return(NA_real_)
  -2 * object$loglik + k * object$npar
}

#' @rdname logLik.mixqr
#' @export
BIC.mixqr <- function(object, ...) {
  if (is.na(object$loglik)) return(NA_real_)
  -2 * object$loglik + log(object$nobs) * object$npar
}

#' Fitted values, residuals and number of observations
#'
#' `fitted()` returns the classified conditional tau-quantile for each
#' observation; `residuals()` the corresponding residuals (or, with
#' `type = "component"`, the full `n x m` residual matrix); `nobs()` the sample
#' size.
#'
#' @param object A `"mixqr"` object.
#' @param type For `residuals`: `"hard"` (classified) or `"component"`.
#' @param ... Unused.
#' @return A numeric vector or matrix.
#' @export
fitted.mixqr <- function(object, ...) object$fitted

#' @rdname fitted.mixqr
#' @export
residuals.mixqr <- function(object, type = c("hard", "component"), ...) {
  type <- match.arg(type)
  if (type == "hard") return(object$residuals)
  residual_matrix(object$x, object$y, object$beta)
}

#' @rdname fitted.mixqr
#' @export
nobs.mixqr <- function(object, ...) object$nobs
