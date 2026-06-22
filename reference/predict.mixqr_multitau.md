# Predict non-crossing component quantiles from a multi-tau fit

Predict non-crossing component quantiles from a multi-tau fit

## Usage

``` r
# S3 method for class 'mixqr_multitau'
predict(object, newdata = NULL, ...)
```

## Arguments

- object:

  A
  [`mixqr_nc()`](https://kvenkita.github.io/mixqr/reference/mixqr_nc.md)
  fit.

- newdata:

  Optional data frame; defaults to the training design.

- ...:

  Unused.

## Value

An `[n, m, L]` array of fitted quantiles. With
`noncrossing = "rearrange"` each component's L quantiles are sorted to
be nondecreasing in `tau` (Chernozhukov et al. 2010), guaranteeing no
crossing.
