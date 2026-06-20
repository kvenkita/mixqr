## Prediction / classification. -----------------------------------------------

#' Predict from a mixqr fit
#'
#' @param object A `"mixqr"` object.
#' @param newdata Optional data frame. If omitted, the training data are used.
#' @param type One of `"quantile"` (per-component conditional tau-quantiles, an
#'   `n x m` matrix), `"quantile_byclass"` (the conditional tau-quantile of each
#'   point's most likely component, a vector), `"posterior"` (responsibilities
#'   `p_ij`), `"class"` (hard labels), or `"density"` (the component
#'   error-density objects).
#' @param ... Unused.
#' @return A matrix, vector, or list depending on `type`.
#'
#' @section Classifying genuinely new x:
#' `"posterior"`, `"class"`, and `"quantile_byclass"` require the RESPONSE in
#' `newdata`, because component membership is inferred from the residual
#' densities. This core therefore cannot assign a class to a covariate vector `x`
#' alone; covariate-based gating (membership as a function of `x`) is provided by
#' the location-varying-gating extension (QMM sub-project 03).
#'
#' @export
predict.mixqr <- function(object, newdata = NULL,
                          type = c("quantile", "quantile_byclass", "posterior",
                                   "class", "density"),
                          ...) {
  type <- match.arg(type)
  if (type == "density") return(object$density)

  if (is.null(newdata)) {
    X <- object$x; yy <- object$y
  } else {
    tt <- object$terms
    X <- stats::model.matrix(stats::delete.response(tt),
                             stats::model.frame(stats::delete.response(tt),
                                                newdata))
    yy <- tryCatch(
      stats::model.response(stats::model.frame(tt, newdata)),
      error = function(e) NULL)
  }

  qfit <- X %*% object$beta
  colnames(qfit) <- paste0("comp", seq_len(object$m))
  if (type == "quantile") return(qfit)

  if (is.null(yy)) {
    stop("type = '", type, "' needs the response variable in `newdata` ",
         "(membership is inferred from residuals). To classify a covariate ",
         "vector x alone, use covariate-based gating (QMM sub-project 03).",
         call. = FALSE)
  }
  e <- as.numeric(yy) - qfit
  num <- matrix(0, nrow(e), object$m)
  for (j in seq_len(object$m)) {
    num[, j] <- object$pi[j] * pmax(object$density[[j]]$eval(e[, j]), 1e-300)
  }
  post <- normalize_rows(num)
  if (type == "posterior") {
    colnames(post) <- paste0("comp", seq_len(object$m))
    return(post)
  }
  cls <- if (object$m == 1L) rep(1L, nrow(post)) else
    max.col(post, ties.method = "first")
  if (type == "class") return(cls)
  ## type == "quantile_byclass": the tau-quantile of each point's chosen component
  qfit[cbind(seq_len(nrow(qfit)), cls)]
}
