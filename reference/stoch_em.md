# Stochastic-EM multiple-imputation variance (Wu & Yao Algorithm 3.1).

Faithful P-step: draws beta ~ N(beta_hat, V_beta), pi ~
rejection-sampled normal (eq. 3.4), and the error density from a
residual/case bootstrap, before refreshing the responsibilities.
`Var(theta) = V_W + (1 + 1/B) V_B` (Little & Rubin 2002).

## Usage

``` r
stoch_em(fit, X, y, weights, vcontrol = mixqr_vcontrol())
```
