make_sparse_mix <- function(n = 450, p = 10, seed = 11) {
  set.seed(seed)
  X <- matrix(rnorm(n * p), n); colnames(X) <- paste0("x", seq_len(p))
  z <- rbinom(n, 1, 0.5)
  eta1 <- 1 + 2 * X[, 1] - 1.5 * X[, 2]
  eta2 <- -1 + 2 * X[, 3] + 1.5 * X[, 4]
  y <- ifelse(z == 0, eta1, eta2) + rnorm(n)
  data.frame(y = y, X)
}

test_that("mixqr_pen recovers component-specific sparsity (SCAD)", {
  skip_if_not_installed("rqPen")
  d <- make_sparse_mix()
  fit <- mixqr_pen(y ~ ., data = d, tau = 0.5, m = 2, penalty = "SCAD",
                   control = mixqr_control(seed = 1))
  av <- selectedVars(fit)
  expect_length(av, 2L)
  truth <- list(c("x1", "x2"), c("x3", "x4"))
  selected <- unique(unlist(av))
  ## every true signal selected somewhere
  expect_true(all(c("x1", "x2", "x3", "x4") %in% selected))
  ## the two components separate the two supports
  hit <- function(s) vapply(truth, function(t) length(intersect(s, t)), integer(1))
  H <- vapply(av, hit, integer(2))      # 2 (truth) x 2 (components)
  expect_true(all(diag(H[, order(apply(H, 2, which.max))]) == 2))
  ## few false positives among the 6 noise covariates
  noise <- paste0("x", 5:10)
  expect_lte(length(intersect(selected, noise)), 1L)
})

test_that("penalty scale matches rqPen for a single component", {
  skip_if_not_installed("rqPen")
  d <- make_sparse_mix()
  X <- as.matrix(d[, -1]); y <- d$y
  f1 <- mixqr_pen(y ~ ., data = d, tau = 0.5, m = 1, penalty = "SCAD",
                  lambda = 0.08)
  direct <- as.numeric(stats::coef(
    rqPen::rq.pen(X, y, tau = 0.5, penalty = "SCAD", lambda = 0.08, alg = "br")))
  expect_lt(max(abs(as.numeric(f1$beta) - direct)), 1e-6)
})

test_that("BIC path selects an interior lambda (not the trivial endpoints)", {
  skip_if_not_installed("rqPen")
  d <- make_sparse_mix()
  fit <- mixqr_pen(y ~ ., data = d, tau = 0.5, m = 2, penalty = "SCAD",
                   nlambda = 40L, control = mixqr_control(seed = 1))
  lam <- fit$selection$lambda
  expect_gt(lam, min(fit$selection$path$lambda))
  expect_lt(lam, max(fit$selection$path$lambda))
  expect_s3_class(fit, "mixqr_pen")
})
