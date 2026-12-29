# What it costs iv_testjfe() in power to report the larger of two p-values. One judge has
# many cases whose outcomes vary `ratio` times as much as those of eight judges with 100
# cases each, who have direct effects of plus or minus a quarter of their standard deviation.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
source(file.path(here, "runner.R")); source(file.path(here, "package_build.R"))
designs <- expand.grid(ratio = c(1, 1.5, 2, 3, 5), big = c(2000, 400))
one <- function(v) {
  j <- rep(1:9, c(v$big, rep(100, 8))); n <- length(j)
  d <- rbinom(n, 1, c(.5, seq(.2, .8, length.out = 8))[j])
  y <- d + c(0, rep(c(.25, -.25), 4))[j] + rnorm(n, sd = c(v$ratio, rep(1, 8))[j])
  suppressWarnings(iv_testjfe(y, d, j, n_boot = 0, parallel = FALSE))$p_values
}
run_designs(paste0("testjfe_price", build), designs, one, reps = 1000, seed = 9e8)
