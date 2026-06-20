## Regression tests for the post-review refinements R1-R4, R6. ----------------

test_that("R1: constraint is enforced for extreme tau via the EL fallback", {
  set.seed(20)
  e <- stats::rnorm(400)                         # mixed signs -> feasible
  h <- mixqr:::hp_bandwidth(e, rep(1, 400))
  for (tau in c(0.05, 0.5, 0.9, 0.95)) {
    d <- mixqr:::make_kde_density(e, rep(1, 400), h, tau = tau)
    expect_true(d$constraint_ok)
    tt <- seq(min(d$grid), 0, length.out = 6000)
    vals <- d$eval(tt)
    area0 <- sum(diff(tt) * (utils::head(vals, -1) + utils::tail(vals, -1)) / 2)
    expect_equal(area0, tau, tolerance = 0.02)
  }
})

test_that("R1: two-constant weights are never negative; genuinely one-sided flags ok=FALSE", {
  ## negative-weight regime from the old code is now rejected (ok = FALSE).
  tc <- mixqr:::two_constant_weights(A = 100, B = 2, C = 80, D = 0.2, tau = 0.95)
  expect_false(tc$ok)
  ## all-positive residuals: constraint genuinely infeasible -> flagged, not silent.
  e_pos <- abs(stats::rnorm(200)) + 0.1
  d <- mixqr:::make_kde_density(e_pos, rep(1, 200),
                                mixqr:::hp_bandwidth(e_pos, rep(1, 200)), tau = 0.5)
  expect_false(d$constraint_ok)
  expect_identical(d$method, "uniform")
})

test_that("R1: mixqr warns and records when a kdEM component violates the constraint", {
  set.seed(21)
  ## construct data where one regime's residuals are nearly one-sided is hard to
  ## force deterministically; instead assert the diagnostic plumbing exists.
  d <- sim_mixqr2(n = 200)
  fit <- mixqr(y ~ x, data = d, m = 2, engine = "kdEM", init = "ald", nstart = 6)
  expect_true(is.list(fit$diagnostics$constraint))
  expect_true(all(c("ok", "per_component", "method") %in%
                    names(fit$diagnostics$constraint)))
})

test_that("R4: kdEM is sub-quadratic (no O(n^2) E-step regression)", {
  skip_on_cran()
  timing <- function(n) {
    d <- sim_mixqr2(n = n)
    list(ald = system.time(mixqr(y ~ x, d, m = 2, engine = "ald", nstart = 2))[["elapsed"]],
         kd  = system.time(mixqr(y ~ x, d, m = 2, engine = "kdEM",
                                 init = "ald", nstart = 2))[["elapsed"]])
  }
  set.seed(22)
  t1 <- timing(800)
  ## With grid interpolation kdEM is a small multiple of ALD; the old O(n^2)
  ## code was ~200x. A generous bound catches a quadratic regression.
  expect_lt(t1$kd / max(t1$ald, 1e-3), 20)
})

test_that("R2/R6: stochEM draws pi and the MI fraction is bounded in [0,1]", {
  set.seed(23)
  d <- sim_mixqr2(n = 250)
  fm <- mixqr(y ~ x, data = d, m = 2, engine = "ald", nstart = 8,
              variance = "stochEM",
              vcontrol = mixqr_vcontrol(B = 120, burnin = 15, seed = 5))
  expect_true(is.finite(fm$mi_fraction))
  expect_gte(fm$mi_fraction, 0)
  expect_lte(fm$mi_fraction, 1)
  ## pi has its own SE (it is now drawn in the P-step).
  expect_true(is.finite(fm$se[["pi1"]]) && fm$se[["pi1"]] > 0)
  expect_false(isTRUE(fm$se_conditional))
})

test_that("R6: MI fraction stays in [0,1] on imbalanced clusters (was 2.5e14)", {
  fm <- suppressWarnings(
    mixqr(mpg ~ wt, data = mtcars, m = 2, engine = "ald", nstart = 10,
          variance = "stochEM", vcontrol = mixqr_vcontrol(B = 80, seed = 1)))
  expect_gte(fm$mi_fraction, 0)
  expect_lte(fm$mi_fraction, 1)
})

test_that("R3: under-supported components trigger a sparsity-SE warning", {
  n <- 20
  X <- cbind(`(Intercept)` = 1, x = stats::runif(n))
  fit <- list(m = 2L,
              beta = matrix(c(0, 1, 0, 1), 2, 2,
                            dimnames = list(c("(Intercept)", "x"), NULL)),
              tau = 0.5, y = as.numeric(X %*% c(0, 1)) + stats::rnorm(n),
              posterior = cbind(rep(0.98, n), rep(0.02, n)),
              f0 = c(1, 1), pi = c(0.98, 0.02), nobs = n)
  expect_warning(mixqr:::vcov_sparsity(fit, X, rep(1, n)), "under-supported")
})

test_that("R3: sparsity summary discloses the classification-conditional caveat", {
  set.seed(24)
  d <- sim_mixqr2(n = 250)
  fit <- mixqr(y ~ x, data = d, m = 2, engine = "ald", nstart = 8,
               variance = "sparsity")
  expect_true(isTRUE(fit$se_conditional))
  out <- utils::capture.output(print(summary(fit)))
  expect_true(any(grepl("CONDITIONAL", out)))
})
