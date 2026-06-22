# K-fold cross-validated held-out negative predictive log-likelihood.

Scores each `m` by the held-out mixture predictive density
`-sum_test log sum_j pi_j g_j(y_i - x_i' beta_j)`, using each engine's
fitted component error densities `g_j` (ALD or KDE). Unlike a
min-component check loss, this PENALISES complexity – extra components
overfit the training density and predict held-out points worse – so it
is a valid cross-`m` selector for either engine (the kdEM density is
available even though it has no global likelihood).

## Usage

``` r
cv_negloglik(
  formula,
  data,
  tau,
  m,
  engine,
  error_density,
  folds,
  nstart,
  control,
  weights
)
```
