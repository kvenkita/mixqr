#' Control parameters for [mixqr()]
#'
#' @param tol Convergence tolerance on the summed absolute parameter change
#'   (Wu & Yao 2016, p. 164). Default `1e-6`.
#' @param maxit Maximum EM iterations. Default `500`.
#' @param reltol Logical; if `TRUE` use the relative criterion
#'   `sum|dtheta| / (sum|theta| + eps) < tol` (recommended because pi and beta
#'   differ in scale). Default `TRUE`.
#' @param bandwidth Optional numeric KDE bandwidth override (kdEM engine). If
#'   `NULL`, Silverman's rule `1.06 * sd * n^(-1/5)` is used per component.
#' @param kde_grid Number of grid points for stored KDE evaluation / plotting.
#'   Default `512`.
#' @param label_order Label-switching constraint: `"slope"` (ascending first
#'   slope coordinate, default -- aligned with the distinct-slope identifiability
#'   of Wu & Yao Thm 2.1), `"intercept"`, or `"slope:k"` for the k-th slope.
#' @param distinct_tol RELATIVE threshold below which component slope vectors are
#'   flagged as near-coincident (near-violation of Wu & Yao Thm 2.1), measured as
#'   `||b_a - b_b|| / (||b_a|| + ||b_b||)`. Default `1e-3`.
#' @param trace Logical; print iteration progress. Default `FALSE`.
#' @param seed Optional integer RNG seed for reproducible multi-start.
#'
#' @return A list of class `"mixqr_control"`.
#' @export
mixqr_control <- function(tol = 1e-6, maxit = 500L, reltol = TRUE,
                          bandwidth = NULL, kde_grid = 512L,
                          label_order = "slope", distinct_tol = 1e-3,
                          trace = FALSE, seed = NULL) {
  structure(list(tol = tol, maxit = as.integer(maxit), reltol = reltol,
                 bandwidth = bandwidth, kde_grid = as.integer(kde_grid),
                 label_order = label_order, distinct_tol = distinct_tol,
                 trace = trace, seed = seed),
            class = "mixqr_control")
}

#' Control parameters for stochastic-EM variance estimation (Algorithm 3.1)
#'
#' @param B Number of imputation draws. Default `500`.
#' @param burnin Burn-in draws discarded before accumulation. Default `50`.
#' @param thin Thinning interval. Default `1`.
#' @param seed Optional integer RNG seed.
#'
#' @return A list of class `"mixqr_vcontrol"`.
#' @export
mixqr_vcontrol <- function(B = 500L, burnin = 50L, thin = 1L, seed = NULL) {
  structure(list(B = as.integer(B), burnin = as.integer(burnin),
                 thin = as.integer(thin), seed = seed),
            class = "mixqr_vcontrol")
}
