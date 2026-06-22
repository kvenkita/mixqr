# Two-constant Hall-Presnell weights (Wu & Yao sec.3 simplification).

Solve `[A B; C D] [w1; w2] = [1; tau]`. Returns the pair and a
feasibility flag (`ok = TRUE` only if both sides are populated, the
system is well-conditioned, and both weights are non-negative).

## Usage

``` r
two_constant_weights(A, B, C, D, tau)
```
