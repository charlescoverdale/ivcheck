# Size and power of the iv_mw(x = ) procedure: Z redrawn from the fitted
# propensity, moments kept if above -sqrt(log log n), larger p-value of the two
# first-stage directions. Reference code, 200 draws. Rejection rates at 5%.
#   old        ivcheck up to 0.1.3
#   pointwise  inequalities at each grid value of x only
#   new        the same and averaged over x: the version now in the package
#   kitagawa   iv_kitagawa() without x, in the power designs (invalid as a test
#              when P(Z = 1 | x) depends on x, so not shown there)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
source(file.path(here, "runner.R")); source(file.path(here, "mw_common.R")); source(file.path(here, "kitagawa_common.R"))
g <- function(..., viol = 0, where = Inf) expand.grid(..., viol = viol, where = where, stringsAsFactors = FALSE)
fs <- c("none", "weak", "strong")
designs <- rbind(
  g(share = c(.5, .35, .2, .1, .05), n = 500, first_stage = fs, conf = c("0", "1"), outcome = "continuous"),
  g(share = c(.5, .1, .05), n = 500, first_stage = fs, conf = "1", outcome = c("discrete", "tied")),
  g(share = c(.5, .1, .05), n = 2000, first_stage = fs, conf = "1", outcome = "continuous"),
  g(share = c(.5, .1), n = c(500, 2000), first_stage = fs, conf = "step", outcome = "continuous"),
  g(share = c(.5, .2), n = c(500, 1000), first_stage = "strong", conf = "0", outcome = "continuous", viol = c(.8, 1.5)),
  g(share = .5, n = c(500, 1000), first_stage = "strong", conf = "1", outcome = "continuous", viol = 1.5),
  g(share = .5, n = c(500, 1000), first_stage = "strong", conf = "0", outcome = "continuous", viol = 1.5, where = 0),
  g(share = c(.5, .2), n = c(500, 1000), first_stage = "strong", conf = "noise", outcome = "continuous", viol = .8))
designs$reps <- ifelse(designs$viol > 0, 200, 500)
one <- function(v) {
  a <- draw_x(v$n, v$share, v$first_stage, v$conf, v$outcome, v$viol, v$where)
  p <- function(average) p_both(setup_mw(a$y, a$d, a$z, a$x, 15, 6, 3, average), d_redraw, k = kap(v$n))[2, 2]
  c(old = p_mw_old(a$y, a$d, a$z, a$x, 200, 15, 6)[[2]],
    pointwise = p(FALSE), new = p(TRUE),
    kitagawa = if (v$viol > 0 && v$conf != "1") p_pooled(a$y, a$d, a$z)[["new"]] else NA)
}
run_designs("mw_size_power", designs, one, reps = 500, seed = 7e6)
