# Shared by the iv_mw(x = ) size and power scripts.
Sys.setenv(R_MAKEVARS_USER = normalizePath(file.path(here, "Makevars")))  # no Fortran libraries needed
Rcpp::sourceCpp(file.path(here, "mw_ref.cpp"), cacheDir = Sys.getenv("SIZE_CACHE", tempdir()))
kap <- function(n) sqrt(log(log(max(n, 3))))
# Cut points: for each grid probability, the achievable cumulative count nearest to it (both, if two are equally near).
y_bins <- function(y, G) {
  cum <- cumsum(table(y)); u <- as.numeric(names(cum)); n <- length(y); cum <- cum[-length(cum)]
  k <- if (length(cum) <= G) seq_along(cum) else sort(unique(unlist(lapply(seq(0.02, 0.98, length.out = G), function(p) { e <- abs(cum - p * n); which(e <= min(e) + 1e-9) }))))
  s <- sort(unique(y)); findInterval(y, s[k], left.open = TRUE) + 1L
}
# average: also test the inequalities averaged over the sample's x.
setup_mw <- function(y, d, z, x, G, XG, order, average = FALSE) {
  if (mean(d[z == 1]) < mean(d[z == 0])) z <- 1L - z
  x <- (x - mean(x)) / sd(x); xg <- sort(unique(quantile(x, seq(.1, .9, length.out = XG), names = FALSE)))
  b <- y_bins(y, G); e <- suppressWarnings(fitted(glm(z ~ poly(x, order), family = binomial())))
  B <- outer(x, 0:order, "^"); Bg <- outer(xg, 0:order, "^"); if (average) Bg <- rbind(Bg, colMeans(B))
  list(B = B, Bg = Bg, bin = b, nb = max(b), z = as.integer(z), d = as.integer(d), e = e)
}
pv <- function(m) apply(m, 2, function(s) mean(s[-1] >= s[1] - 1e-12))
p_mw_old <- function(y, d, z, x, B, G = 50, XG = 20, order = 3) {
  if (mean(d[z == 1]) < mean(d[z == 0])) z <- 1L - z
  yg <- sort(unique(quantile(y, seq(.02, .98, length.out = G), names = FALSE))); xg <- sort(unique(quantile(x, seq(.1, .9, length.out = XG), names = FALSE)))
  s <- mw_old(y, as.integer(d), as.integer(z), outer(x, 0:order, "^"), outer(xg, 0:order, "^"), yg, B, kap(length(y))); c(stat = s[1], p = mean(s[-1] >= s[1]))
}
# p-value from draws taken in batches, stopping once p < 0.05 is ruled out.
# draw(m) returns a matrix: observed statistic in row 1, then m draws.
p_seq <- function(draw, B = 200, batch = 40) {
  k <- 0; m <- 0
  repeat { s <- draw(batch); k <- k + colSums(sweep(s[-1, , drop = FALSE], 2, s[1, ] - 1e-12, ">=")); m <- m + batch
    if (m >= B || all(k >= 0.05 * B)) return(ifelse(k >= 0.05 * B, pmax(k / m, 0.05), k / m)) }
}
# Larger p-value of the two first-stage directions, the second tried only if
# the first rejects. s: from setup_mw(). Returns one p per kappa (first: none).
# NA where the small cell cannot be redrawn; iv_mw() stops with a message then.
p_both <- function(s, draw, ...) tryCatch(p_both1(s, draw, ...), error = function(e) {
  if (!grepl("redraw", conditionMessage(e))) stop(e)
  matrix(NA_real_, 2, 1 + length(list(...)$k))
})
p_both1 <- function(s, draw, ...) {
  p1 <- p_seq(function(m) draw(s, m, ...))
  if (all(p1 >= 0.05)) return(rbind(one_way = p1, both = p1))
  s$z <- 1L - s$z; s$e <- 1 - s$e
  rbind(one_way = p1, both = pmax(p1, p_seq(function(m) draw(s, m, ...))))
}
d_redraw <- function(s, m, fl = 0.15, rel = TRUE, k = numeric()) mw_redraw(s$B, s$Bg, s$bin, s$d, s$z, s$e, s$nb, fl, rel, k, m)
d_wild <- function(s, m, fl = 0.15, rel = TRUE, k = numeric()) mw_wild(s$B, s$Bg, s$bin, s$d, s$z, s$nb, fl, rel, k, m)

# Designs. Everyone's outcome depends on x, and P(Z = 1 | x) may too (conf).
# "step" is a propensity that the logit on a cubic cannot fit. "noise": the
# test is given a covariate that has nothing to do with anything. Compliers'
# outcomes lie far above the rest, as in kitagawa_common.R.
draw_x <- function(n, q, fs, conf, type = "continuous", viol = 0, where = Inf) {
  x <- rnorm(n)
  e <- switch(conf, step = ifelse(x > 0, pmin(1.8 * q, .95), .2 * q), noise = rep(q, n), plogis(qlogis(q) + as.numeric(conf) * x))
  repeat { z <- rbinom(n, 1, e); if (min(sum(z), n - sum(z)) >= 12) break }
  sh <- switch(fs, none = c(.5, .5, 0), weak = c(.45, .5, .05), strong = c(.35, .35, .3))
  ty <- sample(3L, n, TRUE, sh); d <- ifelse(ty == 1, 1L, ifelse(ty == 2, 0L, z))
  l <- c(.3, 0, 4)[ty] + .3 * d + .8 * x + rnorm(n) + viol * z * (ty == 1) * (x < where)
  y <- switch(type, continuous = l, discrete = pmin(pmax(round(l + 2), 0), 6), tied = pmax(0, l - .5))
  list(y = y, d = as.integer(d), z = z, x = if (conf == "noise") rnorm(n) else x)
}
