## Simulation generators reproducing the Wu & Yao (2016) designs. -------------

#' Simulate the Wu & Yao two-component design (eq. 4.1-4.2)
#'
#' `Y = 10 - 10x + e` (component 1) or `Y = -10 + 10x + e` (component 2), with
#' `pi = (0.5, 0.5)`, `x ~ U(0, 1)`, and a bimodal error
#' `e ~ 0.5 N(-1, 1^2) + 0.5 N(2, 2^2)` (median 0; median regression, tau = 0.5).
#'
#' @param n Sample size.
#' @param pi1 Probability of component 1.
#' @return A data frame with columns `x`, `y`, `z` (true component label).
#' @export
sim_mixqr2 <- function(n = 300L, pi1 = 0.5) {
  x <- stats::runif(n)
  z <- ifelse(stats::runif(n) < pi1, 1L, 2L)
  e <- ifelse(stats::runif(n) < 0.5,
              stats::rnorm(n, -1, 1), stats::rnorm(n, 2, 2))
  y <- ifelse(z == 1L, 10 - 10 * x, -10 + 10 * x) + e
  data.frame(x = x, y = y, z = z)
}

#' Simulate the Wu & Yao three-component design (eq. 4.3-4.4)
#'
#' Three components with `pi = (1/3, 1/3, 1/3)`, covariates `x1, x2 ~ U(0, 1)`,
#' means `-20 x1 - 20 x2`, `0`, `20 x1 + 20 x2`, and shifted-lognormal errors
#' `exp(N(1, sigma^2)) - exp(1)` with `sigma^2 in {1, 0.5, 0.25}` (each median 0).
#'
#' @param n Sample size.
#' @return A data frame with columns `x1`, `x2`, `y`, `z`.
#' @export
sim_mixqr3 <- function(n = 300L) {
  x1 <- stats::runif(n); x2 <- stats::runif(n)
  z <- sample.int(3L, n, replace = TRUE)
  s2 <- c(1, 0.5, 0.25)
  e <- exp(stats::rnorm(n, 1, sqrt(s2[z]))) - exp(1)
  mu <- ifelse(z == 1L, -20 * x1 - 20 * x2,
               ifelse(z == 2L, 0, 20 * x1 + 20 * x2))
  data.frame(x1 = x1, x2 = x2, y = mu + e, z = z)
}
