## Component-count selection. -------------------------------------------------

#' K-fold cross-validated held-out negative predictive log-likelihood.
#'
#' Scores each `m` by the held-out mixture predictive density
#' `-sum_test log sum_j pi_j g_j(y_i - x_i' beta_j)`, using each engine's fitted
#' component error densities `g_j` (ALD or KDE). Unlike a min-component check
#' loss, this PENALISES complexity -- extra components overfit the training
#' density and predict held-out points worse -- so it is a valid cross-`m`
#' selector for either engine (the kdEM density is available even though it has
#' no global likelihood).
#' @keywords internal
cv_negloglik <- function(formula, data, tau, m, engine, error_density,
                         folds, nstart, control, weights) {
  n <- nrow(data)
  fold <- sample(rep_len(seq_len(folds), n))
  total <- 0
  for (k in seq_len(folds)) {
    tr <- data[fold != k, , drop = FALSE]
    te <- data[fold == k, , drop = FALSE]
    fit <- suppressWarnings(
      mixqr(formula, tr, tau = tau, m = m, engine = engine,
            error_density = error_density, nstart = nstart, control = control))
    mf <- mixqr_model_frame(formula, te)
    e <- mf$y - mf$X %*% fit$beta                   # n_te x m residuals
    num <- matrix(0, nrow(e), m)
    for (j in seq_len(m)) {
      num[, j] <- fit$pi[j] * pmax(fit$density[[j]]$eval(e[, j]), 1e-300)
    }
    total <- total - sum(log(pmax(rowSums(num), 1e-300)))
  }
  total
}

#' Select the number of mixture components
#'
#' Fits `mixqr` over a range of component counts and scores them by an
#' information criterion or cross-validated check loss.
#'
#' For `criterion %in% c("AIC", "BIC")` the score uses the parametric ALD
#' working-likelihood (the semiparametric kdEM engine has no global likelihood;
#' Wu & Yao 2016, p. 164). Note that AIC/BIC for the *number of mixture
#' components* is heuristic: testing `m` vs `m+1` places a component on the
#' parameter-space boundary (`pi_j = 0`), so the usual penalty asymptotics do not
#' hold (McLachlan & Peel 2000, ch. 6; Chen, Chen & Kalbfleisch 2001). The `"cv"`
#' criterion (cross-validated held-out check loss) avoids the likelihood entirely
#' and works for either engine.
#'
#' @param formula,data,tau,weights Passed to [mixqr()].
#' @param m Integer vector of component counts to try. Default `1:4`.
#' @param criterion `"BIC"` (default), `"AIC"`, or `"cv"`.
#' @param engine Engine to use (`"ald"` or `"kdEM"`). For `"AIC"`/`"BIC"` the
#'   score is always computed with the ALD working likelihood.
#' @param error_density For the kdEM engine.
#' @param folds Number of CV folds when `criterion = "cv"`. Default `5`.
#' @param nstart Multi-starts per fit.
#' @param control A [mixqr_control()] list.
#' @return A list with `table` (data frame of scores by `m`), `best` (chosen `m`),
#'   `criterion`, and `fit` (the chosen model refit on all data).
#' @export
mixqr_select <- function(formula, data, tau = 0.5, m = 1:4,
                         criterion = c("BIC", "AIC", "cv"),
                         engine = "ald", error_density = c("unequal", "equal"),
                         folds = 5L, weights = NULL,
                         nstart = 20L, control = mixqr_control()) {
  criterion <- match.arg(criterion)
  error_density <- match.arg(error_density)

  if (criterion %in% c("AIC", "BIC")) {
    rows <- lapply(m, function(mm) {
      fit <- mixqr(formula, data, tau = tau, m = mm, engine = "ald",
                   nstart = nstart, control = control, weights = weights)
      list(fit = fit, row = data.frame(m = mm, loglik = fit$loglik,
                                       npar = fit$npar, aic = fit$aic,
                                       bic = fit$bic))
    })
    tab <- do.call(rbind, lapply(rows, `[[`, "row"))
    crit <- if (criterion == "BIC") tab$bic else tab$aic
    best_i <- which.min(crit)
    message("Note: AIC/BIC for the number of mixture components is heuristic ",
            "(mixture boundary problem); consider criterion = 'cv'.")
    best_fit <- rows[[best_i]]$fit
  } else {
    if (!is.null(control$seed)) set.seed(control$seed)
    scores <- vapply(m, function(mm)
      cv_negloglik(formula, data, tau, mm, engine, error_density,
                   folds, nstart, control, weights), numeric(1))
    tab <- data.frame(m = m, cv_negloglik = scores)
    best_i <- which.min(scores)
    best_fit <- mixqr(formula, data, tau = tau, m = m[best_i], engine = engine,
                      error_density = error_density, nstart = nstart,
                      control = control, weights = weights)
  }
  list(table = tab, best = m[best_i], criterion = criterion, fit = best_fit)
}
