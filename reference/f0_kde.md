# Nonparametric error density at 0 from (weighted) residuals.

Wu & Yao (2016, p.166) read the sparsity `f(0)` off the kernel density
estimate. Using the KDE value – rather than a parametric/ALD density –
is essential for valid SEs when the true error density is non-ALD (e.g.
bimodal), where the ALD `f(0)` can badly understate the variance.

## Usage

``` r
f0_kde(e, w, h = NULL)
```
