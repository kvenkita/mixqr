test_that("constrained KDE enforces the tau-th quantile = 0 (Wu & Yao eq. 2.6-2.7)", {
  set.seed(1)
  e <- stats::rnorm(300)
  p <- rep(1, 300)
  for (tau in c(0.25, 0.5, 0.75)) {
    h <- mixqr:::hp_bandwidth(e, p)
    d <- mixqr:::make_kde_density(e, p, h, tau = tau, grid_n = 512L)
    tt <- seq(min(d$grid), 0, length.out = 6000)
    vals <- d$eval(tt)
    area0 <- sum(diff(tt) * (utils::head(vals, -1) + utils::tail(vals, -1)) / 2)
    expect_equal(area0, tau, tolerance = 0.02)
  }
})

test_that("constrained KDE integrates to 1", {
  set.seed(2)
  e <- stats::rnorm(300)
  d <- mixqr:::make_kde_density(e, rep(1, 300), mixqr:::hp_bandwidth(e, rep(1, 300)),
                                tau = 0.4, grid_n = 512L)
  tt <- seq(min(d$grid), max(d$grid), length.out = 8000)
  vals <- d$eval(tt)
  total <- sum(diff(tt) * (utils::head(vals, -1) + utils::tail(vals, -1)) / 2)
  expect_equal(total, 1, tolerance = 0.02)
})

test_that("weighted_rq matches quantreg::rq with explicit weights", {
  set.seed(3)
  n <- 200
  x <- stats::runif(n)
  X <- cbind(1, x)
  y <- 2 - 3 * x + stats::rnorm(n)
  w <- stats::runif(n, 0.2, 1)
  b1 <- mixqr:::weighted_rq(X, y, tau = 0.5, w = w)
  b2 <- quantreg::rq(y ~ x, tau = 0.5, weights = w)$coefficients
  expect_equal(unname(b1), unname(b2), tolerance = 1e-6)
})

test_that("E-step responsibilities are valid probabilities", {
  set.seed(4)
  d <- sim_mixqr2(n = 150)
  X <- cbind(1, d$x); y <- d$y
  beta <- matrix(c(10, -10, -10, 10), 2, 2)
  dens <- mixqr:::ald_init_density(matrix(0.5, nrow(X), 2), X, y, beta, tau = 0.5)
  state <- list(pi = c(0.5, 0.5), beta = beta, density = dens, m = 2L, tau = 0.5)
  p <- mixqr:::estep_from_density(state, X, y, tau = 0.5)
  expect_equal(rowSums(p), rep(1, nrow(p)), tolerance = 1e-10)
  expect_true(all(p >= 0 & p <= 1))
})

test_that("ALD engine logLik equals a brute-force mixture log-likelihood", {
  set.seed(5)
  d <- sim_mixqr2(n = 200)
  fit <- mixqr(y ~ x, data = d, tau = 0.5, m = 2, engine = "ald", nstart = 5)
  X <- cbind(1, d$x); e <- d$y - X %*% fit$beta   # residuals, not fitted values
  brute <- sum(log(rowSums(sapply(seq_len(2), function(j)
    fit$pi[j] * mixqr:::ald_density(e[, j], fit$scale[j], 0.5)))))
  expect_equal(fit$loglik, brute, tolerance = 1e-8)
})

test_that("relabel is idempotent and orders by intercept", {
  state <- list(pi = c(0.3, 0.7),
                beta = matrix(c(5, 1, -2, 1), 2, 2),  # intercepts 5, -2
                density = list("a", "b"))
  r1 <- mixqr:::relabel(state, "intercept")
  expect_true(r1$beta[1, 1] <= r1$beta[1, 2])
  r2 <- mixqr:::relabel(r1, "intercept")
  expect_identical(r1$beta, r2$beta)
  expect_identical(r1$pi, r2$pi)
})

test_that("identifiability guard warns on near-coincident slopes", {
  beta <- matrix(c(0, 2, 1, 2.0000001), 2, 2)  # near-equal slopes
  expect_warning(mixqr:::check_distinct_slopes(beta, tol = 1e-4))
})
