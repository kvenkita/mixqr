## Label-switching constraint & identifiability guard (Wu & Yao Thm 2.1). -----

#' Component ordering permutation for a label-switching constraint.
#'
#' @param beta Coefficient matrix `(p+1) x m`.
#' @param label_order `"slope"` (default), `"intercept"`, or `"slope:k"`.
#' @return An integer permutation of the components.
#' @keywords internal
order_components <- function(beta, label_order = "slope") {
  if (identical(label_order, "intercept")) {
    key <- beta[1, ]
  } else if (identical(label_order, "slope") || grepl("^slope:", label_order)) {
    k <- if (identical(label_order, "slope")) 1L
         else as.integer(sub("^slope:", "", label_order))
    row <- min(max(k + 1L, 1L), nrow(beta))   # row 1 is intercept
    key <- beta[row, ]
  } else {
    key <- beta[1, ]
  }
  order(key)
}

#' Permute mixture components to satisfy a label-switching constraint.
#'
#' @param state A state list with `pi`, `beta`, `density`.
#' @param label_order `"slope"` (default), `"intercept"`, or `"slope:k"`.
#' @return The state with components reordered.
#' @keywords internal
relabel <- function(state, label_order = "slope") {
  ord <- order_components(state$beta, label_order)
  if (!identical(ord, seq_along(ord))) {
    state$pi <- state$pi[ord]
    state$beta <- state$beta[, ord, drop = FALSE]
    state$density <- state$density[ord]
  }
  state
}

#' Flag near-coincident component slope vectors (near-violation of Thm 2.1).
#'
#' Uses a scale-RELATIVE distance `||b_a - b_b|| / (||b_a|| + ||b_b||)` so the
#' threshold is meaningful regardless of slope magnitude.
#'
#' @param beta Coefficient matrix `(p+1) x m`.
#' @param tol Relative distinctness threshold.
#' @return The minimum pairwise relative slope distance (invisibly); warns if `< tol`.
#' @keywords internal
check_distinct_slopes <- function(beta, tol = 1e-3) {
  if (nrow(beta) < 2L || ncol(beta) < 2L) return(invisible(Inf))
  slopes <- beta[-1, , drop = FALSE]      # drop intercept row
  m <- ncol(slopes)
  dmin <- Inf
  for (a in seq_len(m - 1L)) {
    for (b in (a + 1L):m) {
      na <- sqrt(sum(slopes[, a]^2)); nb <- sqrt(sum(slopes[, b]^2))
      d <- sqrt(sum((slopes[, a] - slopes[, b])^2)) / (na + nb + 1e-12)
      dmin <- min(dmin, d)
    }
  }
  if (dmin < tol) {
    warning(sprintf(paste0("Component slope vectors are nearly coincident ",
                           "(min distance %.3g < %.3g): identifiability ",
                           "(Wu & Yao Thm 2.1) is borderline; estimates may be ",
                           "unreliable."), dmin, tol), call. = FALSE)
  }
  invisible(dmin)
}
