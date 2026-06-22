# Flag near-coincident component slope vectors (near-violation of Thm 2.1).

Uses a scale-RELATIVE distance `||b_a - b_b|| / (||b_a|| + ||b_b||)` so
the threshold is meaningful regardless of slope magnitude.

## Usage

``` r
check_distinct_slopes(beta, tol = 0.001)
```

## Arguments

- beta:

  Coefficient matrix `(p+1) x m`.

- tol:

  Relative distinctness threshold.

## Value

The minimum pairwise relative slope distance (invisibly); warns if
`< tol`.
