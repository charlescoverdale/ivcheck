# iv_mw(x = ) with a valid instrument: which bootstrap? Rejection rates at 5% of
#   old         ivcheck up to 0.1.3: lower half-lines, sqrt(n) twice, standard errors held fixed
#   redraw      Z redrawn from the fitted propensity, (y, d, x) fixed, everything recomputed
#   redraw_one  the same, with the first-stage direction taken from the sample
#   redraw_ll   redraw, moments kept if above -sqrt(log log n); _bic: above -sqrt(log n)
#   wild, ...   residuals times random signs within cells, standard errors recomputed
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
source(file.path(here, "runner.R")); source(file.path(here, "mw_common.R"))
designs <- expand.grid(share = c(.5, .2, .05), n = 500, first_stage = c("none", "weak", "strong"), conf = c("0", "1", "step"), stringsAsFactors = FALSE)
one <- function(g) {
  a <- draw_x(g$n, g$share, g$first_stage, g$conf); k <- c(kap(g$n), sqrt(log(g$n))); s <- setup_mw(a$y, a$d, a$z, a$x, 15, 6, 3)
  r <- p_both(s, d_redraw, k = k); w <- p_both(s, d_wild, k = k)
  c(old = p_mw_old(a$y, a$d, a$z, a$x, 200, 15, 6)[[2]], redraw_one = r[1, 1], redraw = r[2, 1], redraw_ll = r[2, 2], redraw_bic = r[2, 3],
    wild_one = w[1, 1], wild = w[2, 1], wild_ll = w[2, 2])
}
run_designs("mw_compare", designs, one, reps = 300, seed = 5e6)
