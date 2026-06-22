# Fitted values, residuals and number of observations

[`fitted()`](https://rdrr.io/r/stats/fitted.values.html) returns the
classified conditional tau-quantile for each observation;
[`residuals()`](https://rdrr.io/r/stats/residuals.html) the
corresponding residuals (or, with `type = "component"`, the full `n x m`
residual matrix); [`nobs()`](https://rdrr.io/r/stats/nobs.html) the
sample size.

## Usage

``` r
# S3 method for class 'mixqr'
fitted(object, ...)

# S3 method for class 'mixqr'
residuals(object, type = c("hard", "component"), ...)

# S3 method for class 'mixqr'
nobs(object, ...)
```

## Arguments

- object:

  A `"mixqr"` object.

- ...:

  Unused.

- type:

  For `residuals`: `"hard"` (classified) or `"component"`.

## Value

A numeric vector or matrix.
