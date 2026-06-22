# Component ordering permutation for a label-switching constraint.

Component ordering permutation for a label-switching constraint.

## Usage

``` r
order_components(beta, label_order = "slope")
```

## Arguments

- beta:

  Coefficient matrix `(p+1) x m`.

- label_order:

  `"slope"` (default), `"intercept"`, or `"slope:k"`.

## Value

An integer permutation of the components.
