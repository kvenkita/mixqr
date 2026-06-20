## Register built-in engines on load (the registry is also the 03-06 entry). --

.onLoad <- function(libname, pkgname) {
  register_mixqr_engine("ald", function(tau, m, control)
    ald_engine_ctor(tau, m, control))
  register_mixqr_engine("kdEM", function(tau, m, control)
    kdem_engine_ctor(tau, m, control, variant = "unequal"))
  invisible(NULL)
}
