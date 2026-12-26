# Size of iv_kitagawa() with a valid instrument, two instrument cells: the
# bootstrap of ivcheck up to 0.1.3 (old) against Kitagawa's pooled bootstrap (new).
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
source(file.path(here, "runner.R")); source(file.path(here, "kitagawa_common.R"))
designs <- expand.grid(share = c(.5, .35, .2, .1, .05), n = c(300, 600, 2000),
  first_stage = c("none", "weak", "strong"), outcome = c("continuous", "discrete", "tied"), stringsAsFactors = FALSE)
# one_way: pooled bootstrap, first-stage direction taken from the sample.
# new: pooled bootstrap, larger p-value of the two directions.
one <- function(g) {
  a <- draw_valid(g$n, g$share, g$first_stage, g$outcome)
  c(old = p_old(a$y, a$d, a$z, 200)[[2]], p_pooled(a$y, a$d, a$z))
}
run_designs("kitagawa_size", designs, one, reps = 500, seed = 1e6)
