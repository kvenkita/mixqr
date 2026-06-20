## Engine registry: the extension point for QMM sub-projects 03-06. -----------

.mixqr_engine_registry <- new.env(parent = emptyenv())

#' Register a mixqr EM engine
#'
#' An engine is a constructor `function(tau, m, control)` returning a list of
#' closures with the FROZEN signatures documented in [mixqr_engine_contract()].
#' Sub-projects 03--06 of the QMM suite ship engines this way without forking
#' the driver.
#'
#' @param name Character engine name (e.g. `"ald"`, `"kdEM"`).
#' @param constructor Function `(tau, m, control) -> mixqr_engine` (a list of
#'   closures: `estep`, `mstep_pi`, `mstep_beta`, `update_density`, `loglik`,
#'   `npar`, plus `name`).
#' @return Invisibly `TRUE`.
#' @export
register_mixqr_engine <- function(name, constructor) {
  stopifnot(is.character(name), length(name) == 1L, is.function(constructor))
  assign(name, constructor, envir = .mixqr_engine_registry)
  invisible(TRUE)
}

#' Retrieve a registered mixqr engine constructor
#' @param name Character engine name.
#' @return The constructor function.
#' @export
get_mixqr_engine <- function(name) {
  if (!exists(name, envir = .mixqr_engine_registry, inherits = FALSE)) {
    stop(sprintf("mixqr engine '%s' is not registered. Available: %s",
                 name, paste(list_mixqr_engines(), collapse = ", ")),
         call. = FALSE)
  }
  get(name, envir = .mixqr_engine_registry, inherits = FALSE)
}

#' List registered mixqr engines
#' @return Character vector of engine names.
#' @export
list_mixqr_engines <- function() {
  sort(ls(envir = .mixqr_engine_registry))
}

#' The frozen mixqr engine contract (documentation only)
#'
#' A `mixqr_engine` is a list of closures with these signatures. The generic
#' driver [mixqr_em()] owns convergence, multi-start, labelling and bookkeeping;
#' engines supply only the statistical updates.
#'
#' \describe{
#'   \item{`estep(state, X, y, tau, weights)`}{returns an `n x m` responsibility
#'     matrix `p` whose rows sum to 1.}
#'   \item{`mstep_pi(p, weights)`}{returns a length-`m` mixing-probability vector.}
#'   \item{`mstep_beta(p, X, y, tau, weights, beta_prev)`}{returns a
#'     `(ncol(X)) x m` coefficient matrix (weighted quantile regression).}
#'   \item{`update_density(p, X, y, beta, tau, control)`}{returns a length-`m`
#'     list of density objects, each a list with at least `eval` (a function),
#'     `f0` (density at 0) and `type`.}
#'   \item{`loglik(state, X, y, tau)`}{returns the log-likelihood or `NA`.}
#'   \item{`npar(state)`}{returns the number of free parameters.}
#' }
#'
#' `state` is a list with elements `pi`, `beta`, `density`, `tau`, `m`,
#' `error_density`.
#'
#' @name mixqr_engine_contract
#' @keywords internal
NULL
