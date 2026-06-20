## Submission summary

This is the first CRAN submission of **mixqr**, an implementation of finite
mixtures of quantile regressions (Wu and Yao 2016) with a fast asymmetric-Laplace
path, nonparametric kernel-density component densities, classification-aware
standard errors, and component-count selection.

## Test environments

* Local: Windows 11, R 4.4.x
* (Recommended before submission: win-builder devel + release, R-hub, macOS.)

## R CMD check results

0 ERRORs | 0 WARNINGs | NOTEs as below.

* **New submission.** First submission of this package.
* **Possibly invalid URLs** (`github.com/kvenkita/mixqr`,
  `kvenkita.github.io/mixqr`). The source repository and pkgdown site will be
  public at the time of release. *(Action: create the public GitHub repository and
  GitHub Pages site before submitting, or these URLs may be removed.)*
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
