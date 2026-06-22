# Penalized weighted-QR M-step for one component via rqPen (single lambda). Returns a length-(p+1) coefficient vector (intercept first, unpenalised).

Penalized weighted-QR M-step for one component via rqPen (single
lambda). Returns a length-(p+1) coefficient vector (intercept first,
unpenalised).

## Usage

``` r
penalized_rq(
  X,
  y,
  tau,
  w,
  penalty,
  lambda,
  a = 3.7,
  penalty_factor = NULL,
  beta_prev = NULL,
  gamma = 1
)
```
