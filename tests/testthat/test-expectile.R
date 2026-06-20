test_that("expectile and mquantile engines are registered and reachable via family", {
  expect_true(all(c("expectile", "mquantile") %in% list_mixqr_engines()))
  set.seed(1)
  d <- sim_mixqr2(n = 300)
  fe <- mixqr(y ~ x, data = d, family = "expectile", tau = 0.5, m = 2, nstart = 8)
  expect_identical(fe$engine, "expectile")
  expect_equal(dim(fe$beta), c(2L, 2L))
  expect_true(is.finite(fe$loglik))
  fm <- mixqr(y ~ x, data = d, family = "mquantile", tau = 0.5, m = 2, nstart = 8)
  expect_identical(fm$engine, "mquantile")
})

test_that("expectile mixture recovers a two-component DGP", {
  set.seed(2)
  n <- 600; z <- rbinom(n, 1, 0.55); x <- rnorm(n)
  y <- ifelse(z == 0, 2 - 1.5 * x, -1 + 2 * x) + rnorm(n, 0, 1)
  d <- data.frame(y = y, x = x)
  f <- mixqr(y ~ x, data = d, family = "expectile", tau = 0.5, m = 2, nstart = 12)
  ## components ordered by slope: comp1 ~ -1.5, comp2 ~ +2
  expect_lt(abs(f$beta["x", 1] - (-1.5)), 0.4)
  expect_lt(abs(f$beta["x", 2] - 2.0), 0.4)
  expect_lt(abs(min(f$pi) - 0.45), 0.12)
})

test_that("expectile components are crossing-free in theta (the selling point)", {
  set.seed(3)
  n <- 500; z <- rbinom(n, 1, 0.5); x <- rnorm(n)
  y <- ifelse(z == 0, 1 - x, -1 + x) + rnorm(n, 0, 1)
  d <- data.frame(y = y, x = x)
  ths <- c(0.1, 0.25, 0.5, 0.75, 0.9)
  B <- sapply(ths, function(th)
    mixqr(y ~ x, data = d, family = "expectile", tau = th, m = 2,
          nstart = 8, control = mixqr_control(seed = 7))$beta[, 1])
  xg <- seq(-2, 2, length.out = 11)
  Q <- sapply(seq_along(ths), function(l) B[1, l] + B[2, l] * xg)
  ## each row (fixed x) must be nondecreasing across theta
  expect_true(all(apply(Q, 1, function(r) all(diff(r) >= -1e-6))))
})

test_that("the default quantile (ALD) path is unaffected by the family argument", {
  set.seed(4)
  d <- sim_mixqr2(n = 300)
  f <- mixqr(y ~ x, data = d, tau = 0.5, m = 2, nstart = 8)
  expect_identical(f$engine, "ald")
  expect_identical(f$family %||% "quantile", "quantile")
})
