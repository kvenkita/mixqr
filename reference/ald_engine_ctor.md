# Construct the ALD engine.

Construct the ALD engine.

## Usage

``` r
ald_engine_ctor(tau, m, control = mixqr_control())
```

## Arguments

- tau:

  Quantile level.

- m:

  Number of components.

- control:

  A
  [`mixqr_control()`](https://kvenkita.github.io/mixqr/reference/mixqr_control.md)
  list (unused; kept for signature parity).

## Value

A `mixqr_engine` list of closures.
