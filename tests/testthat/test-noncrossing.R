test_that("mixqr_nc fits a multi-tau mixture with a shared classification", {
  d <- sim_mixqr_cross(n = 160, seed = 1)
  fit <- mixqr_nc(y ~ x, data = d, m = 2, tau = c(0.1, 0.25, 0.5, 0.75, 0.9),
                  control = mixqr_control(seed = 2))
  expect_s3_class(fit, "mixqr_multitau")
  expect_equal(dim(fit$coefficients), c(2L, 2L, 5L))
  expect_length(fit$classification, nrow(d))          # ONE shared classification
  expect_equal(nrow(fit$posterior), nrow(d))
  expect_equal(ncol(fit$posterior), 2L)
})

test_that("rearrangement eliminates within-component crossing", {
  d <- sim_mixqr_cross(n = 160, seed = 1)
  ths <- c(0.1, 0.25, 0.5, 0.75, 0.9)
  f_none <- mixqr_nc(y ~ x, data = d, m = 2, tau = ths, noncrossing = "none",
                     control = mixqr_control(seed = 2))
  expect_gt(f_none$crossing$raw, 0)                   # the problem exists
  f_re <- mixqr_nc(y ~ x, data = d, m = 2, tau = ths, noncrossing = "rearrange",
                   control = mixqr_control(seed = 2))
  P <- predict(f_re)
  expect_equal(dim(P), c(nrow(d), 2L, 5L))
  cross_after <- sum(vapply(seq_len(dim(P)[2]), function(j)
    sum(apply(P[, j, ], 1, function(r) sum(diff(r) < -1e-8))), numeric(1)))
  expect_equal(cross_after, 0)                        # the fix works
})

test_that("the crossing simulator actually produces crossing components", {
  ## a valid location-scale model has non-crossing true quantiles; this DGP
  ## generates the small-sample estimation crossing the method must repair.
  ths <- c(0.1, 0.25, 0.5, 0.75, 0.9)
  rate <- mean(vapply(1:12, function(s) {
    d <- sim_mixqr_cross(n = 120, seed = s)
    X <- cbind(1, d$x)
    B <- sapply(ths, function(t) weighted_rq(X, d$y, t, rep(1, nrow(d))))
    sum(apply(X %*% B, 1, function(r) sum(diff(r) < -1e-8))) > 0
  }, logical(1)))
  expect_gt(rate, 0.4)
})

test_that("multi-tau requires an increasing tau vector of length >= 2", {
  d <- sim_mixqr_cross(n = 80, seed = 1)
  expect_error(mixqr_nc(y ~ x, data = d, m = 2, tau = 0.5), "length >= 2")
})
