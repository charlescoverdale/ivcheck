# Designs for iv_mw(x = ), shared by the size and power scripts.
#
# draw_x(): everyone's outcome depends on x. P(Z = 1 | x) does too if conf is
# "1" or "step" (one level below zero, another above). "noise": the test is
# given a covariate that has nothing to do with anything. Compliers' outcomes
# lie far above the rest, as in kitagawa_common.R. viol: the instrument moves
# the outcome of always-takers, for x below `where`.
draw_x <- function(n, q, fs, conf, type = "continuous", viol = 0, where = Inf) {
  x <- rnorm(n)
  e <- switch(conf, step = ifelse(x > 0, pmin(1.8 * q, .95), .2 * q), noise = rep(q, n), plogis(qlogis(q) + as.numeric(conf) * x))
  repeat { z <- rbinom(n, 1, e); if (min(sum(z), n - sum(z)) >= 12) break }
  sh <- switch(fs, none = c(.5, .5, 0), weak = c(.45, .5, .05), strong = c(.35, .35, .3))
  ty <- sample(3L, n, TRUE, sh); d <- ifelse(ty == 1, 1L, ifelse(ty == 2, 0L, z))
  l <- c(.3, 0, 4)[ty] + .3 * d + .8 * x + rnorm(n) + viol * z * (ty == 1) * (x < where)
  y <- switch(type, continuous = l, discrete = pmin(pmax(round(l + 2), 0), 6), tied = pmax(0, l - .5), binary = as.numeric(l > 1))
  list(y = y, d = as.integer(d), z = z, x = if (conf == "noise") rnorm(n) else x)
}

# draw_hard(): valid designs in which the instrument and the outcome follow the
# same difficult pattern in x.
#   few    five values, up and down
#   ages   40 values, a jump at two of them
#   wave   almost four cycles, wave6 almost eight
#   steep  P(Z = 1 | x) goes from near 0 to near 1, steep2 with few at Z = 1
#   skew   a skewed x
#   index  x is close to a propensity score
draw_hard <- function(n, x, fs) {
  shape <- x
  x <- switch(shape, few = sample(5, n, TRUE), ages = sample(25:64, n, TRUE), wave = , wave6 = runif(n, -2, 2), skew = rexp(n), rnorm(n))
  e <- switch(shape, few = c(.1, .7, .2, .8, .15)[x], ages = ifelse(x %in% 40:50, .6, .1),
              wave = plogis(-.5 + 2 * sin(6 * x)), wave6 = plogis(-.5 + 2 * sin(12 * x)),
              steep = plogis(2 * x), steep2 = plogis(-2 + 3 * x), skew = plogis(-2 + 2 * x), index = plogis(x))
  m <- switch(shape, few = 3 * (x %in% c(2, 4)), ages = 3 * (x %in% 40:50), wave = 3 * sin(6 * x),
              wave6 = 3 * sin(12 * x), steep = , steep2 = 5 * x, skew = 4 * x, index = x)
  z <- rbinom(n, 1, e); u <- runif(n); d <- as.integer(u < .3 + (fs == "strong") * .3 * z)
  list(y = m + u + rnorm(n, sd = if (shape == "index") 1 else .5), d = d, z = z, x = x)
}
