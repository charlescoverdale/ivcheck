# Power of iv_testjfe() as the judges differ less from each other: the direct effect
# of a judge is normal with a standard deviation of 0.2 (50 cases per judge) or 0.1
# (200 cases), and the treated differ from the untreated. `f` is the usual
# first-stage F, which `first_stage` equals here.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
source(file.path(here, "runner.R")); source(file.path(here, "package_build.R"))
designs <- expand.grid(judges = c(20, 40, 3, 5, 10), cases = c(50, 200), half = c(.05, .1, .15, .2, .3))
one <- function(v) {
  j <- rep(seq_len(v$judges), each = v$cases); n <- length(j)
  p <- seq(.5 - v$half, .5 + v$half, length.out = v$judges); w <- rnorm(n)
  d <- as.numeric(pnorm(w) < p[j])
  y <- .5 * d - .5 * w + sqrt(.75) * rnorm(n) + (if (v$cases == 50) .2 else .1) * rnorm(v$judges)[j]
  # Three judges can treat exactly the same number of people by chance. The test then
  # stops: nothing found.
  if (length(unique(tapply(d, j, mean))) == 1L) return(c(p = 1, f = 0))
  r <- suppressWarnings(iv_testjfe(y, d, j, n_boot = 0))
  c(p = r$p_value, f = if (is.null(r$first_stage)) NA else r$first_stage)
}
run_designs(paste0("testjfe_power", build), designs, one, reps = 1000, seed = 7e8)
