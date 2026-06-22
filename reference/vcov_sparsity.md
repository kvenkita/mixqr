# Sparsity standard errors for a fitted mixqr object (eq. 3.3).

Conditional on the fitted classification; under-supported components
trigger a warning. The chosen `variance = "stochEM"` is recommended for
valid inference.

## Usage

``` r
vcov_sparsity(fit, X, weights)
```
