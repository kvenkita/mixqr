# Control parameters for stochastic-EM variance estimation (Algorithm 3.1)

Control parameters for stochastic-EM variance estimation (Algorithm 3.1)

## Usage

``` r
mixqr_vcontrol(B = 500L, burnin = 50L, thin = 1L, seed = NULL)
```

## Arguments

- B:

  Number of imputation draws. Default `500`.

- burnin:

  Burn-in draws discarded before accumulation. Default `50`.

- thin:

  Thinning interval. Default `1`.

- seed:

  Optional integer RNG seed.

## Value

A list of class `"mixqr_vcontrol"`.
