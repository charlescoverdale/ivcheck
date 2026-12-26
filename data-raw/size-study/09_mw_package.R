# Size of iv_mw(x = ) itself where the reference code of 05 does not reach:
# three instrument values, other polynomial orders, the selected order, and 300
# observations. Valid instrument, x related to instrument and outcome. 100
# draws and coarse grids for speed.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
source(file.path(here, "runner.R")); source(file.path(here, "package_build.R")); source(file.path(here, "mw_common.R"))
g <- function(...) expand.grid(..., stringsAsFactors = FALSE)
designs <- rbind(
  g(cells = c("two", "three"), n = 500, share = .1, first_stage = "strong", basis_order = "3"),
  g(cells = "three", n = 500, share = .1, first_stage = c("none", "weak"), basis_order = "3"),
  g(cells = "two", n = 500, share = .2, first_stage = "strong", basis_order = c("1", "5", "auto")),
  g(cells = "two", n = 300, share = c(.5, .15), first_stage = "strong", basis_order = "3"))
one <- function(v) {
  a <- draw_x(v$n, v$share, v$first_stage, "1")
  if (v$cells == "three") { # the first cell split at random: compliers move from it to a third value
    h <- a$z == 0 & runif(v$n) < .15; a$z <- ifelse(a$z == 1, 2, h + 0)
  }
  b <- if (v$basis_order == "auto") "auto" else as.numeric(v$basis_order)
  c(p = suppressWarnings(iv_mw(a$y, a$d, a$z, a$x, basis_order = b, n_boot = 100, x_grid_size = 6, y_grid_size = 15, parallel = FALSE))$p_value)
}
run_designs(paste0("mw_package", build), designs, one, reps = 300, seed = 1e7)
