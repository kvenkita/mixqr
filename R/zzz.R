## Register built-in engines on load (the registry is also the 03-06 entry). --

.onLoad <- function(libname, pkgname) {
  register_mixqr_engine("ald", function(tau, m, control)
    ald_engine_ctor(tau, m, control))
  register_mixqr_engine("kdEM", function(tau, m, control)
    kdem_engine_ctor(tau, m, control, variant = "unequal"))
  register_mixqr_engine("expectile", function(tau, m, control)
    expectile_engine_ctor(tau, m, control))
  register_mixqr_engine("mquantile", function(tau, m, control)
    mquantile_engine_ctor(tau, m, control))
  invisible(NULL)
}
