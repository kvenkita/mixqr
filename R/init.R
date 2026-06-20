## Multi-start initialisation (Wu & Yao p.167-168: multimodality is real). ----

#' One-hot-with-floor responsibility matrix from hard labels.
#' @keywords internal
labels_to_p <- function(labels, m, hot = 0.85) {
  n <- length(labels)
  cold <- (1 - hot) / (m - 1)
  p <- matrix(cold, n, m)
  p[cbind(seq_len(n), labels)] <- hot
  p
}

#' k-means seed on standardised (x, y).
#' @keywords internal
seed_kmeans <- function(X, y, m) {
  feat <- if (ncol(X) > 1L) {
    cbind(scale(X[, -1, drop = FALSE]), scale(y))
  } else {
    matrix(scale(y), ncol = 1)
  }
  feat[!is.finite(feat)] <- 0
  km <- tryCatch(stats::kmeans(feat, centers = m, nstart = 5),
                 error = function(e) NULL)
  if (is.null(km)) return(seed_random(nrow(X), m))
  labels_to_p(km$cluster, m)
}

#' Random seed (row-normalised uniform); never the degenerate constant 1/m.
#' @keywords internal
seed_random <- function(n, m) {
  normalize_rows(matrix(stats::runif(n * m), n, m))
}

#' Generate `nstart` initial responsibility matrices.
#'
#' @param X,y Design and response.
#' @param m Number of components.
#' @param strategy `"ald"`, `"kmeans"`, `"random"`, or `"manual"`.
#' @param nstart Number of starts.
#' @param manual Optional user `p` matrix when `strategy == "manual"`.
#' @return A list of `nstart` `n x m` responsibility matrices.
#' @keywords internal
init_seeds <- function(X, y, m, strategy = "ald", nstart = 20L, manual = NULL) {
  n <- nrow(X)
  if (strategy == "manual") {
    if (is.null(manual)) stop("init = 'manual' requires `manual` responsibilities.",
                              call. = FALSE)
    stopifnot(nrow(manual) == n, ncol(manual) == m)
    return(list(normalize_rows(manual)))
  }
  seeds <- vector("list", nstart)
  ## First seed: k-means (deterministic, usually a good basin); rest random.
  seeds[[1]] <- if (strategy == "random") seed_random(n, m) else seed_kmeans(X, y, m)
  for (s in seq_len(nstart)[-1]) seeds[[s]] <- seed_random(n, m)
  seeds
}
