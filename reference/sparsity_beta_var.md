# Sparsity variance for one component (Koenker-Bassett / eq. 3.3). `V(beta_j) = tau(1-tau)/f0^2 * solve(X' W X)`, W = diag(responsibility\*weights).

Sparsity variance for one component (Koenker-Bassett / eq. 3.3).
`V(beta_j) = tau(1-tau)/f0^2 * solve(X' W X)`, W =
diag(responsibility\*weights).

## Usage

``` r
sparsity_beta_var(X, wj, f0, tau, label = NULL)
```
