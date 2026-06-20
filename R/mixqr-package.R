#' mixqr: Finite Mixtures of Quantile Regressions
#'
#' Frequentist estimation of finite mixtures of tau-quantile regressions
#' (clusterwise / mixture-of-experts quantile regression) at a fixed quantile
#' level. Two engines are provided: a fast parametric asymmetric-Laplace (ALD)
#' mixture EM with a genuine likelihood and AIC/BIC, and the kernel-density EM
#' of Wu and Yao (2016) with nonparametric component error densities constrained
#' to have their tau-th quantile equal to zero.
#'
#' @section Main entry points:
#' \itemize{
#'   \item [mixqr()] -- fit a mixture of quantile regressions.
#'   \item [mixqr_select()] -- choose the number of components by AIC/BIC.
#'   \item [sim_mixqr2()], [sim_mixqr3()] -- Wu & Yao simulation designs.
#'   \item [register_mixqr_engine()] -- register a custom EM engine (the
#'         extension point for the QMM suite sub-projects 03--06).
#' }
#'
#' @references
#' Wu, Q. and Yao, W. (2016). Mixtures of quantile regressions.
#' \emph{Computational Statistics & Data Analysis} 93, 162--176.
#'
#' Hall, P. and Presnell, B. (1999). Density estimation under constraints.
#' \emph{Journal of Computational and Graphical Statistics} 8, 259--277.
#'
#' Koenker, R. and Bassett, G. (1978). Regression quantiles.
#' \emph{Econometrica} 46, 33--50.
#'
#' @importFrom stats AIC BIC logLik nobs vcov coef fitted residuals predict confint
#' @keywords internal
"_PACKAGE"
