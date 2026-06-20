## Tests for the final polish batch: R12, R14. -------------------------------

test_that("R14: predict(type='quantile_byclass') equals fitted on training data", {
  set.seed(200)
  d <- sim_mixqr2(n = 200)
  fit <- mixqr(y ~ x, d, m = 2, engine = "ald", nstart = 8)
  qb <- predict(fit, type = "quantile_byclass")
  expect_length(qb, 200L)
  expect_equal(unname(qb), unname(fitted(fit)), tolerance = 1e-8)
})

test_that("R14: classifying a new x without the response errors with 03 guidance", {
  set.seed(201)
  d <- sim_mixqr2(n = 150)
  fit <- mixqr(y ~ x, d, m = 2, engine = "ald", nstart = 5)
  expect_error(predict(fit, newdata = data.frame(x = 0.5), type = "class"),
               "sub-project 03")
})

test_that("R12: total_iter is reported and >= the best start's iter", {
  set.seed(202)
  d <- sim_mixqr2(n = 150)
  fit <- mixqr(y ~ x, d, m = 2, engine = "ald", nstart = 5)
  expect_true(!is.null(fit$total_iter))
  expect_gte(fit$total_iter, fit$iter)
})

test_that("R12: collapsing a component (m too large) warns", {
  set.seed(203)
  d <- sim_mixqr2(n = 120)
  expect_warning(mixqr(y ~ x, d, m = 8, engine = "ald", nstart = 4),
                 "collapsed")
})

test_that("R3 (calibration): stochEM slope SE tracks the empirical SD", {
  skip_on_cran()
  set.seed(204)
  reps <- 25L; slope1 <- se1 <- numeric(reps)
  for (r in seq_len(reps)) {
    d <- sim_mixqr2(n = 400)
    f <- suppressWarnings(mixqr(y ~ x, d, m = 2, engine = "ald", nstart = 6,
                               variance = "stochEM",
                               vcontrol = mixqr_vcontrol(B = 50, burnin = 10)))
    slope1[r] <- f$beta[2, 1]
    se1[r] <- f$se[["comp1:x"]]
  }
  ratio <- mean(se1) / sd(slope1)
  ## With the nonparametric-f0 fix this ratio is ~1; the pre-fix ALD-f0 code
  ## gave ~0.55. A floor well above that catches a regression.
  expect_gt(ratio, 0.75)
})
