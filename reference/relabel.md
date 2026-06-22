# Permute mixture components to satisfy a label-switching constraint.

Permute mixture components to satisfy a label-switching constraint.

## Usage

``` r
relabel(state, label_order = "slope")
```

## Arguments

- state:

  A state list with `pi`, `beta`, `density`.

- label_order:

  `"slope"` (default), `"intercept"`, or `"slope:k"`.

## Value

The state with components reordered.
