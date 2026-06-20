## Tests for refinement batch 2: R5 (data/golden), R7 (selection), R8
## (identifiability), R10 (rank check + confint). ------------------------------

test_that("R5: engine dataset ships and fits two regimes", {
  expect_true(exists("engine"))
  expect_equal(nrow(engine), 88L)
  expect_true(all(c("equivalence", "nox") %in% names(engine)))
  fit <- mixqr(equivalence ~ nox, data = engine, tau = 0.5, m = 2,
               engine = "ald", nstart = 15)
  expect_s3_class(fit, "mixqr")
  expect_equal(length(unique(fit$classification)), 2L)
  expect_true(all(is.finite(fit$beta)))
})

test_that("R5 (golden): ALD recovers Wu & Yao Table 1 means over replications", {
  skip_on_cran()
  set.seed(100)
  reps <- 40
  B <- matrix(NA_real_, reps, 4); P <- numeric(reps)
  for (r in seq_len(reps)) {
    d <- sim_mixqr2(n = 400)
    f <- mixqr(y ~ x, d, m = 2, engine = "ald", nstart = 15)
    B[r, ] <- as.numeric(f$beta)          # ordered by slope: comp1 slope<comp2
    P[r] <- f$pi[1]
  }
  mb <- colMeans(B)
  ## ordered by slope: comp1 = (int 10, slope -10), comp2 = (int -10, slope 10)
  expect_equal(mb[1], 10, tolerance = 1.0)    # comp1 intercept
  expect_equal(mb[2], -10, tolerance = 1.0)   # comp1 slope
  expect_equal(mb[3], -10, tolerance = 1.0)   # comp2 intercept
  expect_equal(mb[4], 10, tolerance = 1.0)    # comp2 slope
  expect_equal(mean(P), 0.5, tolerance = 0.1)
})

test_that("R7: cross-validated selection works for both engines", {
  set.seed(101)
  d <- sim_mixqr2(n = 200)
  sel <- mixqr_select(y ~ x, d, tau = 0.5, m = 1:3, criterion = "cv",
                      engine = "ald", folds = 3, nstart = 4,
                      control = mixqr_control(seed = 1))
  expect_true("cv_negloglik" %in% names(sel$table))
  expect_true(sel$best %in% 1:3)
  expect_s3_class(sel$fit, "mixqr")
  ## kdEM CV path also runs (small to stay fast).
  selk <- mixqr_select(y ~ x, d, tau = 0.5, m = 1:2, criterion = "cv",
                       engine = "kdEM", folds = 2, nstart = 2,
                       control = mixqr_control(seed = 1))
  expect_true(selk$best %in% 1:2)
})

test_that("R7: AIC/BIC selection emits the mixture-boundary caveat", {
  set.seed(102)
  d <- sim_mixqr2(n = 200)
  expect_message(
    mixqr_select(y ~ x, d, tau = 0.5, m = 1:2, criterion = "BIC", nstart = 4),
    "heuristic")
})

test_that("R8: default label order is slope-based and orders accordingly", {
  expect_identical(mixqr_control()$label_order, "slope")
  state <- list(pi = c(0.4, 0.6),
                beta = matrix(c(0, 3, 1, 1), 2, 2),  # slopes 3, 1
                density = list("a", "b"))
  r <- mixqr:::relabel(state, "slope")
  expect_true(r$beta[2, 1] <= r$beta[2, 2])          # ascending slope
})

test_that("R8: relative distinctness threshold flags near-coincident slopes", {
  ## slopes 2.0 and 2.0001 -> relative distance ~ 2.5e-5 < 1e-3 -> warn
  expect_warning(mixqr:::check_distinct_slopes(matrix(c(0, 2, 1, 2.0001), 2, 2),
                                               tol = 1e-3))
  ## well-separated slopes -> no warning
  expect_silent(mixqr:::check_distinct_slopes(matrix(c(0, -10, 1, 10), 2, 2),
                                              tol = 1e-3))
})

test_that("R10: rank-deficient design gives a clean error", {
  set.seed(103)
  n <- 100; x <- stats::runif(n)
  d <- data.frame(y = 1 + x + stats::rnorm(n), x = x, x2 = x)   # x2 == x
  expect_error(mixqr(y ~ x + x2, d, m = 2, engine = "ald", nstart = 3),
               "rank-deficient")
})

test_that("R10: confint returns Wald intervals containing the estimates", {
  set.seed(104)
  d <- sim_mixqr2(n = 300)
  fit <- mixqr(y ~ x, d, m = 2, engine = "ald", nstart = 10,
               variance = "stochEM",
               vcontrol = mixqr_vcontrol(B = 80, seed = 2))
  ci <- confint(fit)
  expect_equal(ncol(ci), 2L)
  est <- c(as.numeric(fit$beta), fit$pi[1])
  expect_true(all(ci[, 1] <= est & est <= ci[, 2]))
  ## no SEs -> informative error
  fit0 <- mixqr(y ~ x, d, m = 2, engine = "ald", nstart = 5)
  expect_error(confint(fit0), "No standard errors")
})
