# Power of iv_mw(x = ), beside iv_kitagawa() where that is a valid test too (the
# instrument does not depend on x). Share of samples rejected at 5%, 200 draws.
#   few values: the outcome is cut into 2, 3, 5 or 20 groups of equal size.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
source(file.path(here, "runner.R")); source(file.path(here, "package_build.R")); source(file.path(here, "mw_designs.R"))
g <- function(..., where = Inf, values = Inf) expand.grid(..., where = where, values = values, stringsAsFactors = FALSE)
designs <- rbind(
  g(share = c(.5, .2), n = c(500, 1000), conf = "0", viol = c(.8, 1.5)),
  g(share = .5, n = c(500, 1000), conf = "1", viol = 1.5),
  g(share = .5, n = c(500, 1000), conf = "0", viol = 1.5, where = 0),
  g(share = c(.5, .2), n = c(500, 1000), conf = "noise", viol = .8),
  g(share = .5, n = c(500, 1000), conf = "0", viol = 1.5, values = c(2, 3, 5, 20)))
one <- function(v) {
  a <- draw_x(v$n, v$share, "strong", v$conf, viol = v$viol, where = v$where)
  if (is.finite(v$values)) a$y <- findInterval(rank(a$y), v$n * seq_len(v$values - 1) / v$values)
  p <- function(f, ...) suppressWarnings(f(a$y, a$d, a$z, ..., n_boot = 200, parallel = FALSE))$p_value
  c(mw = p(iv_mw, x = a$x), kitagawa = if (v$conf == "1") NA else p(iv_kitagawa))
}
run_designs(paste0("mw_power", build), designs, one, reps = 400, seed = 7e6)
