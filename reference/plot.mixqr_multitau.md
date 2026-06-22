# Plot the non-crossing component quantile curves of a multi-tau fit

Overlays, for each component, the (rearranged, non-crossing) fitted
quantile curves at every `tau` against the first covariate.

## Usage

``` r
# S3 method for class 'mixqr_multitau'
plot(x, ...)
```

## Arguments

- x:

  A
  [`mixqr_nc()`](https://kvenkita.github.io/mixqr/reference/mixqr_nc.md)
  fit.

- ...:

  Passed to
  [`graphics::matplot()`](https://rdrr.io/r/graphics/matplot.html).

## Value

`x`, invisibly.
