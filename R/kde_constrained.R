## Constrained KDE with constraint-preserving weights (Wu & Yao eq. 2.5-2.8). --
##
## Two weight schemes are used to enforce the tau-th quantile = 0 constraint:
##   (1) the two-constant Hall-Presnell simplification (Wu & Yao sec.3), used when
##       it is feasible AND yields non-negative weights; and
##   (2) a per-point Hall-Presnell / empirical-likelihood tilt (Hall & Presnell
##       1999) as a constraint-preserving fallback when (1) is infeasible
##       (one-sided components, tau near 0/1) or would return negative weights.
## If neither can satisfy the constraint (genuinely infeasible), uniform weights
## are used and `constraint_ok = FALSE` is recorded so the caller can warn.

#' Two-constant Hall-Presnell weights (Wu & Yao sec.3 simplification).
#'
#' Solve `[A B; C D] [w1; w2] = [1; tau]`. Returns the pair and a feasibility
#' flag (`ok = TRUE` only if both sides are populated, the system is
#' well-conditioned, and both weights are non-negative).
#' @keywords internal
two_constant_weights <- function(A, B, C, D, tau) {
  det <- A * D - B * C
  if (A <= 0 || B <= 0 || abs(det) < 1e-12) {
    return(list(w = c(NA_real_, NA_real_), ok = FALSE))
  }
  w1 <- (D - B * tau) / det
  w2 <- (A * tau - C) / det
  list(w = c(w1, w2), ok = is.finite(w1) && is.finite(w2) && w1 >= 0 && w2 >= 0)
}

#' Back-compatible name: the two-constant weight pair (see [two_constant_weights()]).
#' @keywords internal
solve_hp_weights <- function(A, B, C, D, tau) two_constant_weights(A, B, C, D, tau)$w

#' Per-point Hall-Presnell / empirical-likelihood weights enforcing the constraint.
#'
#' Returns non-negative per-point weights `w_i` with `sum(w_i) = 1` and
#' `sum(w_i v_i) = tau` (so the resulting KDE has its tau-th quantile = 0),
#' obtained by the KL-from-`p` tilt `w_i propto p_i / (1 + lambda (v_i - tau))`
#' with `lambda` solving the moment constraint (Hall & Presnell 1999; Owen 2001).
#' Returns `NULL` if the constraint is infeasible (tau outside the range of `v`).
#' @keywords internal
hp_el_weights <- function(p, v, tau) {
  p <- p / sum(p)
  vmin <- min(v); vmax <- max(v)
  if (!(vmin < tau && tau < vmax)) return(NULL)        # constraint infeasible
  g <- function(lam) sum(p * (v - tau) / (1 + lam * (v - tau)))
  lo <- -1 / (vmax - tau) + 1e-8
  hi <-  1 / (tau - vmin) - 1e-8
  lam <- tryCatch(stats::uniroot(g, c(lo, hi))$root, error = function(e) NULL)
  if (is.null(lam)) return(NULL)
  w <- p / (1 + lam * (v - tau))
  if (any(!is.finite(w)) || any(w < 0)) return(NULL)
  w / sum(w)
}

#' Silverman bandwidth for a (weighted) residual vector.
#' @keywords internal
hp_bandwidth <- function(e, p, override = NULL) {
  if (!is.null(override)) return(override)
  n_eff <- sum(p)
  if (n_eff <= 1) n_eff <- length(e)
  h <- 1.06 * wsd(e, p) * n_eff^(-1 / 5)
  max(h, 1e-6)
}

#' Build one constraint-preserving KDE density object from residual points.
#'
#' The public `eval` closure uses O(n + G) linear interpolation off the stored
#' grid (DESIGN sec.2.2), not an O(n^2) kernel re-sum, so the E-step scales
#' linearly. The grid density and `f0` are computed exactly.
#' @keywords internal
make_kde_density <- function(e_pts, p_pts, h, tau, grid_n = 512L) {
  v <- stats::pnorm(-e_pts / h)               # v_i = int_{-inf}^0 K_h(t - e) dt
  I1 <- e_pts <= 0
  A <- sum(p_pts[I1]); B <- sum(p_pts[!I1])
  C <- sum((p_pts * v)[I1]); D <- sum((p_pts * v)[!I1])

  tc <- two_constant_weights(A, B, C, D, tau)
  if (tc$ok) {
    pt_w <- p_pts * ifelse(I1, tc$w[1], tc$w[2])
    method <- "2const"; ok <- TRUE; wpair <- tc$w
  } else {
    el <- hp_el_weights(p_pts, v, tau)
    if (!is.null(el)) {
      pt_w <- el; method <- "el"; ok <- TRUE; wpair <- c(NA_real_, NA_real_)
    } else {
      pt_w <- p_pts / sum(p_pts)              # best effort; constraint NOT met
      method <- "uniform"; ok <- FALSE; wpair <- c(NA_real_, NA_real_)
    }
  }

  ## Grid density via the binned/FFT KDE (Silverman 1986 sec.3.5; stats::density)
  ## -- O(n + G log G), not the O(G*n) outer-product sum. pt_w are the
  ## constraint-preserving weights and sum to 1.
  pt_w <- pt_w / sum(pt_w)
  rng <- range(e_pts)
  from <- rng[1] - 4 * h; to <- rng[2] + 4 * h
  dd <- stats::density(e_pts, weights = pt_w, bw = h, kernel = "gaussian",
                       n = grid_n, from = from, to = to)
  grid <- dd$x; dens <- pmax(dd$y, 0)

  ## O(n) interpolating evaluator (rule = 2: ~0 in the Gaussian tails outside grid).
  eval_fun <- function(t) {
    out <- stats::approx(grid, dens, xout = t, rule = 2)$y
    out[!is.finite(out)] <- 0
    pmax(out, 0)
  }
  f0 <- eval_fun(0)

  list(type = "kde", grid = grid, dens = dens, eval = eval_fun,
       f0 = max(f0, 0), h = h, weights = wpair, n_eff = A + B,
       method = method, constraint_ok = ok)
}

#' Constrained KDE update for all components (eq. 2.5 unequal / eq. 2.8 equal).
#'
#' @param e Residual matrix `n x m`.
#' @param p Responsibility matrix `n x m`.
#' @param tau Quantile level.
#' @param variant `"unequal"` (per-component g_j) or `"equal"` (pooled g).
#' @param control A [mixqr_control()] list (bandwidth override, grid size).
#' @return A length-`m` list of density objects, each with an `eval` closure,
#'   `f0`, `grid`, and a `constraint_ok` flag.
#'
#' @details Exported as part of the mixqr extension API (see [weighted_rq()]).
#' @keywords internal
#' @export
constrained_kde <- function(e, p, tau, variant = c("unequal", "equal"),
                            control = mixqr_control()) {
  variant <- match.arg(variant)
  m <- ncol(e)
  grid_n <- control$kde_grid
  if (variant == "unequal") {
    out <- vector("list", m)
    for (j in seq_len(m)) {
      h <- hp_bandwidth(e[, j], p[, j], control$bandwidth)
      out[[j]] <- make_kde_density(e[, j], p[, j], h, tau, grid_n)
    }
    return(out)
  }
  e_all <- as.numeric(e)
  p_all <- as.numeric(p)
  h <- hp_bandwidth(e_all, p_all, control$bandwidth)
  shared <- make_kde_density(e_all, p_all, h, tau, grid_n)
  rep(list(shared), m)
}
