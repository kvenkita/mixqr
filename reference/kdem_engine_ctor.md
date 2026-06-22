# Construct the kdEM (Wu & Yao) engine.

Construct the kdEM (Wu & Yao) engine.

## Usage

``` r
kdem_engine_ctor(
  tau,
  m,
  control = mixqr_control(),
  variant = c("unequal", "equal")
)
```

## Arguments

- tau:

  Quantile level.

- m:

  Number of components.

- control:

  A
  [`mixqr_control()`](https://kvenkita.github.io/mixqr/reference/mixqr_control.md)
  list.

- variant:

  `"unequal"` (per-component g_j, eq. 2.5) or `"equal"` (pooled g, eq.
  2.8).

## Value

A `mixqr_engine` list of closures.
