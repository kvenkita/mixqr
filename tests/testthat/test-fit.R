accuracy2 <- function(cls, z) {
  max(mean(cls == z), mean(cls == (3L - z)))   # label-swap-invariant for m = 2
}

test_that("ALD engine recovers the Wu & Yao 2-component design (eq. 4.1-4.2)", {
  set.seed(11)
  d <- sim_mixqr2(n = 500)
  fit <- mixqr(y ~ x, data = d, tau = 0.5, m = 2, engine = "ald",
               nstart = 25, control = mixqr_control(seed = 11))
  ## components: intercepts approx +-10, slopes approx -+10 (order by intercept).
  expect_equal(unname(fit$pi), c(0.5, 0.5), tolerance = 0.12)
  ints <- sort(fit$beta[1, ])
  expect_true(ints[1] < 0 && ints[2] > 0)
  expect_gt(accuracy2(fit$classification, d$z), 0.85)
})

test_that("kdEM engine fits and enforces the density constraint", {
  set.seed(12)
  d <- sim_mixqr2(n = 300)
  fit <- mixqr(y ~ x, data = d, tau = 0.5, m = 2, engine = "kdEM",
               error_density = "unequal", init = "ald", nstart = 10,
               control = mixqr_control(seed = 12))
  expect_s3_class(fit, "mixqr")
  expect_true(is.na(fit$loglik))                 # semiparametric: no likelihood
  ## each component density has tau-quantile ~ 0
  for (j in seq_len(2)) {
    tt <- seq(min(fit$density[[j]]$grid), 0, length.out = 4000)
    vals <- fit$density[[j]]$eval(tt)
    area0 <- sum(diff(tt) * (utils::head(vals, -1) + utils::tail(vals, -1)) / 2)
    expect_equal(area0, 0.5, tolerance = 0.05)
  }
})

test_that("m = 1 reduces to a single quantile regression", {
  set.seed(13)
  x <- stats::runif(200); y <- 1 + 2 * x + stats::rnorm(200)
  d <- data.frame(x = x, y = y)
  fit <- mixqr(y ~ x, data = d, tau = 0.5, m = 1, engine = "ald", nstart = 1)
  rqcoef <- quantreg::rq(y ~ x, tau = 0.5, data = d)$coefficients
  expect_equal(unname(fit$beta[, 1]), unname(rqcoef), tolerance = 1e-4)
})

test_that("S3 methods, prediction and selection work", {
  set.seed(14)
  d <- sim_mixqr2(n = 250)
  fit <- mixqr(y ~ x, data = d, tau = 0.5, m = 2, engine = "ald",
               nstart = 10, variance = "sparsity")
  expect_output(print(fit))
  expect_output(print(summary(fit)))
  expect_true(is.matrix(coef(fit)))
  expect_true(is.matrix(vcov(fit)))
  expect_false(is.na(AIC(fit)))
  expect_false(is.na(BIC(fit)))
  q <- predict(fit, type = "quantile")
  expect_equal(dim(q), c(250L, 2L))
  cl <- predict(fit, type = "class")
  expect_length(cl, 250L)
  expect_length(fitted(fit), 250L)
  expect_length(residuals(fit), 250L)
  sel <- mixqr_select(y ~ x, data = d, tau = 0.5, m = 1:3, nstart = 5)
  expect_true(sel$best %in% 1:3)
  expect_equal(nrow(sel$table), 3L)
})

test_that("stochastic-EM variance returns SEs and a separability diagnostic", {
  set.seed(15)
  d <- sim_mixqr2(n = 200)
  fit <- mixqr(y ~ x, data = d, tau = 0.5, m = 2, engine = "ald", nstart = 8,
               variance = "stochEM",
               vcontrol = mixqr_vcontrol(B = 60, burnin = 10, seed = 1))
  expect_true(!is.null(fit$se))
  expect_true(all(is.finite(fit$se)))
  expect_true(is.finite(fit$mi_fraction))
})

test_that("custom engines plug into the frozen contract (03-06 entry point)", {
  ## A trivial stub engine: ALD updates but fixed (degenerate) density.
  register_mixqr_engine("stub", function(tau, m, control) {
    eng <- mixqr:::ald_engine_ctor(tau, m, control)
    eng$name <- "stub"
    eng
  })
  expect_true("stub" %in% list_mixqr_engines())
  set.seed(16)
  d <- sim_mixqr2(n = 150)
  fit <- mixqr(y ~ x, data = d, tau = 0.5, m = 2, engine = "stub", nstart = 5)
  expect_s3_class(fit, "mixqr")
  expect_equal(fit$engine, "stub")
})

test_that("crossing / class-stability diagnostics are reserved (NULL in core)", {
  set.seed(17)
  d <- sim_mixqr2(n = 120)
  fit <- mixqr(y ~ x, data = d, m = 2, engine = "ald", nstart = 3)
  expect_null(fit$diagnostics$crossing)
  expect_null(fit$diagnostics$class_stability)
})
