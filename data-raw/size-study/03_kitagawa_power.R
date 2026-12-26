# Power of iv_kitagawa() in balanced and uneven designs with two cells: the
# bootstrap of versions up to 0.1.3 (old) against the pooled bootstrap, with the
# first-stage direction taken from the sample (one_way) or both tried (new).
# The instrument moves the outcome of always-takers directly by `viol`.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
source(file.path(here, "runner.R")); source(file.path(here, "kitagawa_common.R"))
designs <- rbind(
  expand.grid(share = .5, n = c(300, 600, 2000), first_stage = c("none", "weak", "strong"),
    outcome = c("continuous", "tied"), viol = c(.4, .8), stringsAsFactors = FALSE),
  expand.grid(share = .1, n = c(600, 2000), first_stage = c("weak", "strong"), outcome = "continuous", viol = .8, stringsAsFactors = FALSE))
one <- function(g) {
  a <- draw_valid(g$n, g$share, g$first_stage, g$outcome, viol = g$viol)
  c(old = p_old(a$y, a$d, a$z, 200)[[2]], p_pooled(a$y, a$d, a$z))
}
run_designs("kitagawa_power", designs, one, reps = 400, seed = 3e6)
