## Plotting: data + component lines, and error-density panels (Figs 1, 3-5). --

#' Plot a mixqr fit
#'
#' Draws the data coloured by hard classification with the component
#' quantile-regression lines, and a panel of the estimated component error
#' densities (mirroring Wu & Yao Figs. 1, 3--5).
#'
#' @param x A `"mixqr"` object.
#' @param which `"both"` (default), `"fit"`, or `"density"`.
#' @param ... Passed to [graphics::plot()].
#' @return Invisibly `x`.
#' @export
plot.mixqr <- function(x, which = c("both", "fit", "density"), ...) {
  which <- match.arg(which)
  X <- x$x; y <- x$y; cls <- x$classification
  has_single_x <- ncol(X) == 2L
  xv <- if (ncol(X) >= 2L) X[, 2] else seq_along(y)
  xlab <- if (ncol(X) >= 2L) x$xnames[2] else "index"

  if (which == "both") {
    op <- graphics::par(mfrow = c(1, 2)); on.exit(graphics::par(op))
  }

  if (which %in% c("both", "fit")) {
    graphics::plot(xv, y, col = cls + 1L, pch = cls,
                   xlab = xlab, ylab = "y",
                   main = sprintf("mixqr (%s, tau = %g)", x$engine, x$tau), ...)
    if (has_single_x) {
      for (j in seq_len(x$m)) {
        graphics::abline(a = x$beta[1, j], b = x$beta[2, j],
                         col = j + 1L, lwd = 2)
      }
    }
    graphics::legend("topright", legend = paste0("comp", seq_len(x$m)),
                     col = seq_len(x$m) + 1L, pch = seq_len(x$m), bty = "n")
  }

  if (which %in% c("both", "density")) {
    grids <- lapply(x$density, function(d) {
      if (!is.null(d$grid)) d$grid else seq(-5, 5, length.out = 256)
    })
    g <- range(unlist(grids))
    tt <- seq(g[1], g[2], length.out = 256)
    dens <- vapply(x$density, function(d) d$eval(tt), numeric(length(tt)))
    graphics::matplot(tt, dens, type = "l", lty = 1, lwd = 2,
                      col = seq_len(x$m) + 1L,
                      xlab = "residual", ylab = "density",
                      main = "Component error densities")
    graphics::abline(v = 0, col = "grey60", lty = 3)
    graphics::legend("topright", legend = paste0("comp", seq_len(x$m)),
                     col = seq_len(x$m) + 1L, lty = 1, lwd = 2, bty = "n")
  }
  invisible(x)
}
