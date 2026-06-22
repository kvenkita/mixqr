# Penalized M-step over all components -\> (ncol(X) x m) coefficient matrix.

Penalized M-step over all components -\> (ncol(X) x m) coefficient
matrix.

## Usage

``` r
mstep_beta_penalized(
  p,
  X,
  y,
  tau,
  weights,
  beta_prev = NULL,
  penalty = "SCAD",
  lambda = 0.1,
  a = 3.7,
  penalty_factor = NULL,
  gamma = 1
)
```
