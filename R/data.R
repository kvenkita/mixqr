#' Engine ethanol-combustion data (Brinkman 1981)
#'
#' Measurements from a single-cylinder automobile test engine burning ethanol,
#' exhibiting two homogeneous regimes when the equivalence ratio is regressed on
#' nitrous-oxide concentration -- the engine example of Wu & Yao (2016, Fig. 5).
#' Derived from the public-domain `ethanol` data redistributed in the `lattice`
#' package (Brinkman 1981).
#'
#' @format A data frame with 88 rows and 3 columns:
#' \describe{
#'   \item{equivalence}{equivalence ratio: richness of the air/ethanol mix
#'     (response).}
#'   \item{nox}{concentration of nitrous oxide (NO and NO2) in the exhaust,
#'     normalized by engine work (predictor).}
#'   \item{compression}{compression ratio of the engine.}
#' }
#'
#' @source Brinkman, N. D. (1981). Ethanol fuel -- a single-cylinder engine study
#'   of efficiency and exhaust emissions. \emph{SAE Transactions} 90, 1410--1427.
#'   Redistributed via the \pkg{lattice} package `ethanol` dataset.
#'
#' @references Wu, Q. and Yao, W. (2016). Mixtures of quantile regressions.
#'   \emph{CSDA} 93, 162--176.
#'
#' @examples
#' fit <- mixqr(equivalence ~ nox, data = engine, tau = 0.5, m = 2)
#' summary(fit)
"engine"
