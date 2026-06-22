# Package index

## Model fitting

The main entry point and its control settings.
[`mixqr()`](https://kvenkita.github.io/mixqr/reference/mixqr.md) also
hosts the expectile and M-quantile component-loss families via its
`family =` argument.

- [`mixqr()`](https://kvenkita.github.io/mixqr/reference/mixqr.md) : Fit
  a finite mixture of quantile regressions

- [`mixqr_control()`](https://kvenkita.github.io/mixqr/reference/mixqr_control.md)
  :

  Control parameters for
  [`mixqr()`](https://kvenkita.github.io/mixqr/reference/mixqr.md)

- [`mixqr_vcontrol()`](https://kvenkita.github.io/mixqr/reference/mixqr_vcontrol.md)
  : Control parameters for stochastic-EM variance estimation (Algorithm
  3.1)

## Model selection

- [`mixqr_select()`](https://kvenkita.github.io/mixqr/reference/mixqr_select.md)
  : Select the number of mixture components

## Variable selection

Component-specific penalized selection of covariates.

- [`mixqr_pen()`](https://kvenkita.github.io/mixqr/reference/mixqr_pen.md)
  : Fit a penalized (variable-selecting) mixture of quantile regressions
- [`selectedVars()`](https://kvenkita.github.io/mixqr/reference/selectedVars.md)
  : Active (selected) covariates per component of a penalized mixqr fit

## Non-crossing / multi-quantile

Joint estimation at several quantile levels with shared classification
and guaranteed non-crossing.

- [`mixqr_nc()`](https://kvenkita.github.io/mixqr/reference/mixqr_nc.md)
  : Fit a joint multi-tau mixture of quantile regressions (non-crossing,
  shared labels)
- [`predict(`*`<mixqr_multitau>`*`)`](https://kvenkita.github.io/mixqr/reference/predict.mixqr_multitau.md)
  : Predict non-crossing component quantiles from a multi-tau fit
- [`plot(`*`<mixqr_multitau>`*`)`](https://kvenkita.github.io/mixqr/reference/plot.mixqr_multitau.md)
  : Plot the non-crossing component quantile curves of a multi-tau fit
- [`sim_mixqr_cross()`](https://kvenkita.github.io/mixqr/reference/sim_mixqr_cross.md)
  : Simulate a two-component mixture whose per-tau fits cross (for O4
  validation)

## Estimates, inference, and prediction

Extract coefficients, standard errors, intervals, and predictions.

- [`summary(`*`<mixqr>`*`)`](https://kvenkita.github.io/mixqr/reference/summary.mixqr.md)
  : Summarize a mixqr fit
- [`coef(`*`<mixqr>`*`)`](https://kvenkita.github.io/mixqr/reference/coef.mixqr.md)
  : Component coefficients of a mixqr fit
- [`confint(`*`<mixqr>`*`)`](https://kvenkita.github.io/mixqr/reference/confint.mixqr.md)
  : Confidence intervals for a mixqr fit
- [`vcov(`*`<mixqr>`*`)`](https://kvenkita.github.io/mixqr/reference/vcov.mixqr.md)
  : Variance-covariance matrix of a mixqr fit
- [`predict(`*`<mixqr>`*`)`](https://kvenkita.github.io/mixqr/reference/predict.mixqr.md)
  : Predict from a mixqr fit
- [`fitted(`*`<mixqr>`*`)`](https://kvenkita.github.io/mixqr/reference/fitted.mixqr.md)
  [`residuals(`*`<mixqr>`*`)`](https://kvenkita.github.io/mixqr/reference/fitted.mixqr.md)
  [`nobs(`*`<mixqr>`*`)`](https://kvenkita.github.io/mixqr/reference/fitted.mixqr.md)
  : Fitted values, residuals and number of observations
- [`logLik(`*`<mixqr>`*`)`](https://kvenkita.github.io/mixqr/reference/logLik.mixqr.md)
  [`AIC(`*`<mixqr>`*`)`](https://kvenkita.github.io/mixqr/reference/logLik.mixqr.md)
  [`BIC(`*`<mixqr>`*`)`](https://kvenkita.github.io/mixqr/reference/logLik.mixqr.md)
  : Log-likelihood, AIC and BIC of a mixqr fit
- [`plot(`*`<mixqr>`*`)`](https://kvenkita.github.io/mixqr/reference/plot.mixqr.md)
  : Plot a mixqr fit

## Simulation and data

Reproducible designs and the bundled example dataset.

- [`sim_mixqr2()`](https://kvenkita.github.io/mixqr/reference/sim_mixqr2.md)
  : Simulate the Wu & Yao two-component design (eq. 4.1-4.2)
- [`sim_mixqr3()`](https://kvenkita.github.io/mixqr/reference/sim_mixqr3.md)
  : Simulate the Wu & Yao three-component design (eq. 4.3-4.4)
- [`engine`](https://kvenkita.github.io/mixqr/reference/engine.md) :
  Engine ethanol-combustion data (Brinkman 1981)

## Extending mixqr

The engine contract and reusable building blocks for custom EM engines
and companion packages (QMM sub-projects 03-06).

- [`register_mixqr_engine()`](https://kvenkita.github.io/mixqr/reference/register_mixqr_engine.md)
  : Register a mixqr EM engine
- [`get_mixqr_engine()`](https://kvenkita.github.io/mixqr/reference/get_mixqr_engine.md)
  : Retrieve a registered mixqr engine constructor
- [`list_mixqr_engines()`](https://kvenkita.github.io/mixqr/reference/list_mixqr_engines.md)
  : List registered mixqr engines
- [`weighted_rq()`](https://kvenkita.github.io/mixqr/reference/weighted_rq.md)
  : Weighted quantile regression for one mixture component
- [`constrained_kde()`](https://kvenkita.github.io/mixqr/reference/constrained_kde.md)
  : Constrained KDE update for all components (eq. 2.5 unequal / eq. 2.8
  equal).

## Package

- [`mixqr-package`](https://kvenkita.github.io/mixqr/reference/mixqr-package.md)
  : mixqr: An Extensible Framework for Mixtures of Quantile and
  Expectile Regressions
