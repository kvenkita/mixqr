# Weighted asymmetric-least-squares fit for one component (IRLS). Minimises sum_i w_i \|theta - I(e_i\<0)\| (y_i - x_i'b)^2 (Newey-Powell eq. 1).

Weighted asymmetric-least-squares fit for one component (IRLS).
Minimises sum_i w_i \|theta - I(e_i\<0)\| (y_i - x_i'b)^2 (Newey-Powell
eq. 1).

## Usage

``` r
weighted_expectile_ls(
  X,
  y,
  tau,
  w,
  beta_prev = NULL,
  maxit = 100L,
  tol = 1e-08
)
```
