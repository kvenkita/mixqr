# Simulate a two-component mixture whose per-tau fits cross (for O4 validation)

One component is well-behaved; the other has a near-flat slope and
strong heteroscedasticity (error scale growing across the design), so
its independently fitted per-tau quantile lines cross in finite samples
– exactly the within-component crossing Wu & Yao (2016, sec.5) flag as
common "when the sample size is small." Use to demonstrate that
`noncrossing = "none"` crosses while `"rearrange"` does not. (A valid
location-scale model has non-crossing true quantiles; crossing here is
the finite-sample estimation artefact the method repairs.)

## Usage

``` r
sim_mixqr_cross(n = 160, seed = NULL)
```

## Arguments

- n:

  Sample size (default 160; crossing is a small-sample phenomenon).

- seed:

  Optional RNG seed.

## Value

A data frame with columns `y`, `x`, and the true label `z`.
