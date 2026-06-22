# Per-point Hall-Presnell / empirical-likelihood weights enforcing the constraint.

Returns non-negative per-point weights `w_i` with `sum(w_i) = 1` and
`sum(w_i v_i) = tau` (so the resulting KDE has its tau-th quantile = 0),
obtained by the KL-from-`p` tilt
`w_i propto p_i / (1 + lambda (v_i - tau))` with `lambda` solving the
moment constraint (Hall & Presnell 1999; Owen 2001). Returns `NULL` if
the constraint is infeasible (tau outside the range of `v`).

## Usage

``` r
hp_el_weights(p, v, tau)
```
