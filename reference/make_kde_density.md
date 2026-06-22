# Build one constraint-preserving KDE density object from residual points.

The public `eval` closure uses O(n + G) linear interpolation off the
stored grid (DESIGN sec.2.2), not an O(n^2) kernel re-sum, so the E-step
scales linearly. The grid density and `f0` are computed exactly.

## Usage

``` r
make_kde_density(e_pts, p_pts, h, tau, grid_n = 512L)
```
