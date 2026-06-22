## Submission summary

This is the first CRAN submission of **mixqr** (version 0.2.0), an extensible
expectation-maximization (EM) framework for finite mixtures of quantile
regressions (Wu and Yao 2016): a single EM substrate -- a fast asymmetric-Laplace
path and the nonparametric kernel-density EM -- with an engine/extension contract,
classification-aware standard errors, and component-count selection. On that
platform it additionally provides expectile and M-quantile component-loss families
(Newey and Powell 1987; Breckling and Chambers 1988), component-specific
penalized variable selection (a quantile analogue of Khalili and Chen 2007, the
penalized M-step delegated to the suggested package rqPen), and joint
multi-quantile estimation with a shared latent classification and non-crossing
component curves (Chernozhukov, Fernandez-Val and Galichon 2010).

## Test environments

* Local: Windows 11, R 4.4.3
* win-builder: R-devel and R-release -- both 0 ERRORs, 0 WARNINGs, 1 NOTE
  (the new-submission / possibly-misspelled-words NOTE described below).
* R-hub v2 (GitHub Actions): Linux, macOS, macOS (arm64), Windows.

## R CMD check results

0 ERRORs | 0 WARNINGs | NOTEs as below.

* **New submission.** First submission of this package.
* The CRAN incoming check flags possibly-misspelled words in the Title and
  Description; these are author surnames (Breckling, Khalili, Newey, Presnell,
  Yao) and standard statistical terms (clusterwise, expectile), all spelled
  correctly and used intentionally.
* The source repository (`github.com/kvenkita/mixqr`) and pkgdown site
  (`kvenkita.github.io/mixqr`) are public and live.
* `rqPen` is used only inside `mixqr_pen()` behind a `requireNamespace()` guard,
  so it is correctly declared in Suggests (not Imports).
* `docs/` and `_pkgdown.yml` are excluded from the build via `.Rbuildignore`.
* The "unable to verify current time" / pandoc NOTEs are local-environment
  artifacts and do not occur on CRAN's check machines.

## Downstream dependencies

None on CRAN yet. The companion package **mixqrgate** imports mixqr and will be
submitted only after mixqr is accepted.

## References

Wu, Q. and Yao, W. (2016). Mixtures of quantile regressions.
*Computational Statistics & Data Analysis* 93, 162-176.
doi:10.1016/j.csda.2014.04.014
