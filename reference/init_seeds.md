# Generate `nstart` initial responsibility matrices.

Generate `nstart` initial responsibility matrices.

## Usage

``` r
init_seeds(X, y, m, strategy = "ald", nstart = 20L, manual = NULL)
```

## Arguments

- X, y:

  Design and response.

- m:

  Number of components.

- strategy:

  `"ald"`, `"kmeans"`, `"random"`, or `"manual"`.

- nstart:

  Number of starts.

- manual:

  Optional user `p` matrix when `strategy == "manual"`.

## Value

A list of `nstart` `n x m` responsibility matrices.
