# Does the size of iv_kitagawa() with the pooled bootstrap depend on se_floor
# (xi in Kitagawa 2015, who suggests 0.05 to 0.1)? Valid instrument, reference
# code, 200 draws, rejection rates at 5%.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
source(file.path(here, "runner.R")); source(file.path(here, "kitagawa_common.R"))
designs <- expand.grid(share = c(.5, .35, .1), n = c(300, 600), first_stage = c("none", "weak", "strong"), stringsAsFactors = FALSE)
one <- function(g) {
  a <- draw_valid(g$n, g$share, g$first_stage, "continuous"); xi <- c(xi_0.01 = .01, xi_0.05 = .05, xi_0.1 = .1, xi_0.15 = .15)
  vapply(xi, function(k) p_pooled(a$y, a$d, a$z, k)[["new"]], 0)
}
run_designs("se_floor", designs, one, reps = 500, seed = 9e6)
