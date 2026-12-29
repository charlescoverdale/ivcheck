# Size of iv_testjfe() with a valid instrument when one of 20 judges has few cases and
# an outcome that varies five times as much as for the others, who have 200 each.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
source(file.path(here, "runner.R")); source(file.path(here, "package_build.R"))
designs <- data.frame(cases = c(2, 5, 10), spread = 5)
one <- function(v) {
  j <- rep(1:20, c(rep(200, 19), v$cases)); n <- length(j)
  d <- rbinom(n, 1, seq(.2, .8, length.out = 20)[j])
  c(p = suppressWarnings(iv_testjfe(d + rnorm(n, sd = ifelse(j == 20, v$spread, 1)), d, j, n_boot = 0))$p_value)
}
run_designs(paste0("testjfe_small", build), designs, one, reps = 3000, seed = 8e8)
