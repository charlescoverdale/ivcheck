# Size of iv_testjfe() with a valid instrument: covariates that differ between
# judges (court dummies), basis_order = 2 when people sort on gains, two power
# designs, designs in which the variance of the outcome differs between courts or
# judges or judges have few cases, and designs in which the treated differ from the
# untreated and judges are weak. `rho` is the correlation between the noise in the
# outcome and the resistance to treatment.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
source(file.path(here, "runner.R")); source(file.path(here, "package_build.R"))
g <- function(...) expand.grid(..., stringsAsFactors = FALSE)
base <- function(...) { a <- list(...); d <- list(order = 1L, x = "none", judges = 40, cases = 50, uneven = FALSE, low = .2, high = .8, levels = 2, weights = 0, sd = 1, rho = 0, viol = 0, method = "asymptotic")
  d[names(a)] <- a; do.call(g, d) }
range <- function(d, ...) do.call(rbind, lapply(list(c(.02, .2), c(.8, .98), c(.05, .95)), function(r) { d$low <- r[1]; d$high <- r[2]; d }))
designs <- rbind(
  base(x = c("none", "court", "court and age")), base(x = "court", uneven = TRUE),
  range(base(x = "court")), range(base(x = "court", uneven = TRUE)),
  base(x = "court", levels = 3), base(x = "court", levels = 3, uneven = TRUE, cases = 100),
  base(x = c("court", "court and age"), weights = 1), base(x = "age, very uneven", judges = 6, cases = 100),
  base(x = c("court", "court and age"), method = "bootstrap"),
  range(base(order = 2L, cases = c(50, 200))), range(base(order = 2L, cases = 200, uneven = TRUE)),
  range(base(order = 2L, cases = 200, sd = .3)), base(order = 2L, cases = c(50, 200), low = .3, high = .7, sd = c(.3, 1)),
  base(order = 2L, cases = 200, weights = 1), base(order = 2L, judges = 10, cases = 200),
  base(order = 2L, x = c("court", "court and age"), cases = c(50, 200)), base(order = 2L, x = "court", cases = 200, weights = 1, uneven = TRUE),
  base(order = 2L, x = "age, very uneven", judges = 6, cases = 200),
  base(order = 2L, cases = 50, method = "bootstrap"), base(order = 2L, x = "court and age", cases = 50, method = "bootstrap"),
  base(x = c("none", "court"), viol = .4), base(order = 2L, x = c("none", "court"), cases = 200, viol = .3),
  base(low = .4, high = .6, rho = .8, x = c("court and age", "age, very uneven"), cases = 100), base(low = .4, high = .6, rho = .8, levels = 3, cases = 100),
  base(low = .4, high = .6, rho = .8, weights = 1, cases = 100), base(low = .4, high = .6, rho = .8, uneven = TRUE, cases = 100),
  base(low = .4, high = .6, rho = .8, method = "bootstrap"), base(order = 2L, low = .4, high = .6, rho = .8, cases = c(50, 200)),
  base(order = 2L, rho = .8, cases = c(50, 200)), base(order = 2L, x = "court and age", rho = .8, cases = 200), base(rho = .8, viol = .4))
designs$spread <- "equal"
uneven <- base(x = "", judges = 0, cases = 0)[rep(1, 40), ]
uneven$spread <- c("rates 6% big, 40% small", "rates 15% big, 40% small", "rates 30% everywhere", "rates 40% big, 6% small",
  "rates 5% to 50%, equal courts", "sd 1 big, 2 small", "sd 1 big, 2 small, 20 cases", "gains vary, 400 to 50 cases", "gains vary, 1000 to 50 cases",
  "40 judges of 50", "100 judges of 2", "100 judges of 3", "100 judges of 5", "3 judges of 50", "lognormal", "2% outcome, 50 cases",
  "2% outcome, 20 to 400 cases", "rates 6% and 40%, weights", "one judge of 5",
  "weak, 100 judges of 50", "weak, 40 judges of 50", "weak, 40 judges of 200", "weak, 100 judges of 50, rho 0.5", "none, 40 judges of 50",
  "strong, 20 judges of 1000", "weak, sd 1 and 4", "weak, 200 calm and 20 wild", "weak, courts", "weak, 10% outcome",
  "weak, 20 calm and 2 at 5", "weak, 20 calm and 2 at 10", "weak, 20 calm and 2 at 30", "weak, 41 calm and 2 at 16", "weak, 2 calm and 2 at 3",
  "weak, 5 judges of 200", "weak, 3 judges of 200", "2% outcome, one of 5000", "0.5% outcome, one of 5000",
  "counts, 1% very large", "spending, 1% very large")
designs <- rbind(designs, uneven)
designs$reps <- if (build != "") 300 else ifelse(designs$spread == "equal", 1000, 2000)
draw <- function(v) {
  K <- v$judges; m <- if (v$uneven) sample(round(exp(seq(log(v$cases / 4), log(v$cases * 4), length.out = K)) / 1.55)) else rep(v$cases, K)
  j <- rep(seq_len(K), m); n <- length(j); court <- (seq_len(K) - 1) %% (K / 4) + 1
  p <- seq(v$low, v$high, length.out = K)                                  # judge k sits in court k mod K/4
  u <- runif(n); e <- v$sd * (sqrt(1 - v$rho^2) * rnorm(n) - v$rho * qnorm(u)); age <- rnorm(n)
  y <- e; x <- NULL
  if (v$levels == 2) { d <- as.numeric(u <= p[j]); gain <- if (v$order > 1) 2 - 3 * u else 1; y <- y + d * gain }
  else { p2 <- p * sample(seq(.3, .7, length.out = K)); d <- (u <= p[j]) + (u <= p2[j]); y <- y + (d >= 1) + .5 * (d >= 2) }
  if (grepl("court", v$x)) { y <- y + rnorm(K / 4)[court[j]]; x <- model.matrix(~ factor(court[j]))[, -1] }
  if (grepl("and age", v$x)) { age <- age + .5 * sin(j); y <- y + age; x <- cbind(x, age) }
  if (grepl("very", v$x)) { age <- age + 3 * (j == 1); y <- y + age; x <- cbind(age = age) }   # one judge gets very different cases
  y <- y + v$viol * (j %in% c(3, 11)) - v$viol * (j %in% c(8, 20))
  list(y = y, d = d, j = j, x = x, w = if (v$weights > 0) exp(rnorm(n, sd = v$weights)))
}
# Judges in courts, with cases assigned at random within a court. `centre` is the
# base rate (binary outcome) or, with `sd`, the mean outcome of each court.
in_courts <- function(court, m, centre, sd = NULL, w = NULL) {
  lenient <- .3 + ave(seq_along(court), court, FUN = function(i) seq(0, .4, length.out = length(i)))
  j <- rep(seq_along(court), m); cc <- court[j]; n <- length(j); d <- rbinom(n, 1, lenient[j])
  y <- if (is.null(sd)) rbinom(n, 1, centre[cc] + .05 * d) else centre[cc] + d + rnorm(n, sd = sd[cc])
  list(y = y, d = d, j = j, x = model.matrix(~ factor(cc))[, -1], w = if (!is.null(w)) rexp(n) * w[cc] + .2)
}
# The treated have worse luck than the untreated: `rho` ties the noise to resistance.
selected <- function(K, m, range, rho = .8, sd = 1, courts = FALSE, rare = FALSE) {
  m <- rep_len(m, K); j <- rep(seq_len(K), m); n <- length(j); v <- rnorm(n); court <- (j - 1) %% 10 + 1
  d <- as.numeric(pnorm(v) < seq(range[1], range[2], length.out = K)[j]); e <- sqrt(1 - rho^2) * rnorm(n) - rho * v
  y <- if (rare) as.numeric(e > qnorm(.9)) else d + rep_len(sd, K)[j] * e
  if (courts) list(y = y + rnorm(10)[court], d = d, j = j, x = model.matrix(~ factor(court))[, -1]) else list(y = y, d = d, j = j)
}
# Judges in two courts, with outcomes that vary `times` as much in the second
two_courts <- function(judges, m, times) {
  court <- rep(1:2, judges); j <- rep(seq_along(court), each = m); cc <- court[j]; n <- length(j); v <- rnorm(n)
  d <- as.numeric(pnorm(v) < unlist(lapply(judges, function(k) seq(.4, .6, length.out = k)))[j])
  list(y = cc + d + c(1, times)[cc] * (.6 * rnorm(n) - .8 * v), d = d, j = j, x = cbind(court = as.numeric(cc == 2)))
}
no_courts <- function(K, m, outcome) {
  m <- rep_len(m, K); j <- rep(seq_len(K), m); n <- length(j); d <- rbinom(n, 1, seq(.2, .8, length.out = K)[j])
  list(y = outcome(d, n), d = d, j = j)
}
draw_uneven <- function(spread) {
  court <- c(rep(1:3, each = 3), rep(4:5, each = 8)); m <- c(rep(400, 9), rep(75, 16)); big <- c(1, 1, 1, 0, 0) == 1
  gains <- function(d, n) d * rnorm(n, 1, 2) + rnorm(n); plain <- function(d, n) d + rnorm(n)
  switch(spread,
    "rates 6% big, 40% small" = in_courts(court, m, ifelse(big, .06, .4)), "rates 15% big, 40% small" = in_courts(court, m, ifelse(big, .15, .4)),
    "rates 30% everywhere" = in_courts(court, m, rep(.3, 5)), "rates 40% big, 6% small" = in_courts(court, m, ifelse(big, .4, .06)),
    "rates 5% to 50%, equal courts" = in_courts(rep(1:10, each = 4), rep(100, 40), seq(.05, .5, length.out = 10)),
    "sd 1 big, 2 small" = in_courts(court, m, 1:5, sd = ifelse(big, 1, 2)), "sd 1 big, 2 small, 20 cases" = in_courts(court, c(rep(200, 9), rep(20, 16)), 1:5, sd = ifelse(big, 1, 2)),
    "gains vary, 400 to 50 cases" = no_courts(20, round(seq(400, 50, length.out = 20)), gains), "gains vary, 1000 to 50 cases" = no_courts(20, round(seq(1000, 50, length.out = 20)), gains),
    "40 judges of 50" = no_courts(40, 50, plain), "100 judges of 2" = no_courts(100, 2, plain), "100 judges of 3" = no_courts(100, 3, plain), "100 judges of 5" = no_courts(100, 5, plain),
    "3 judges of 50" = no_courts(3, 50, plain), "lognormal" = no_courts(20, 100, function(d, n) d + exp(rnorm(n, sd = 1.3))),
    "2% outcome, 50 cases" = no_courts(40, 50, function(d, n) rbinom(n, 1, .02)),
    "2% outcome, 20 to 400 cases" = no_courts(40, round(exp(seq(log(20), log(400), length.out = 40))), function(d, n) rbinom(n, 1, .02 + .02 * d)),
    "2% outcome, one of 5000" = no_courts(5, c(20, 20, 5000, 20, 20), function(d, n) rbinom(n, 1, .02)),
    "0.5% outcome, one of 5000" = no_courts(5, c(100, 100, 5000, 100, 100), function(d, n) rbinom(n, 1, .005)),
    "counts, 1% very large" = no_courts(5, c(50, 50, 1000, 50, 50), function(d, n) rpois(n, .3) + 30 * rbinom(n, 1, .01)),
    "spending, 1% very large" = no_courts(5, c(50, 50, 1000, 50, 50), function(d, n) rlnorm(n, 3) + rbinom(n, 1, .01) * rlnorm(n, 8)),
    "rates 6% and 40%, weights" = in_courts(court, m, ifelse(big, .06, .4), w = ifelse(big, 1, 4)),
    "one judge of 5" = { a <- no_courts(20, c(rep(200, 19), 5), plain); a$y <- a$d + rnorm(length(a$j), sd = ifelse(a$j == 20, 2, 1)); a },
    "weak, 100 judges of 50" = selected(100, 50, c(.4, .6)), "weak, 40 judges of 50" = selected(40, 50, c(.4, .6)), "weak, 40 judges of 200" = selected(40, 200, c(.4, .6)),
    "weak, 100 judges of 50, rho 0.5" = selected(100, 50, c(.4, .6), rho = .5), "none, 40 judges of 50" = selected(40, 50, c(.5, .5)),
    "strong, 20 judges of 1000" = selected(20, 1000, c(.2, .7)), "weak, sd 1 and 4" = selected(40, 50, c(.4, .6), sd = c(1, 4)),
    "weak, 200 calm and 20 wild" = selected(40, c(200, 20), c(.4, .6), sd = c(1, 4)), "weak, courts" = selected(40, 100, c(.4, .6), courts = TRUE),
    "weak, 10% outcome" = selected(40, 50, c(.4, .6), rare = TRUE),
    "weak, 20 calm and 2 at 5" = two_courts(c(20, 2), 100, 5), "weak, 20 calm and 2 at 10" = two_courts(c(20, 2), 100, 10),
    "weak, 20 calm and 2 at 30" = two_courts(c(20, 2), 100, 30), "weak, 41 calm and 2 at 16" = two_courts(c(41, 2), 200, 16), "weak, 2 calm and 2 at 3" = two_courts(c(2, 2), 400, 3),
    "weak, 5 judges of 200" = selected(5, 200, c(.4, .6)), "weak, 3 judges of 200" = selected(3, 200, c(.4, .6)))
}
# The Sargan test that fixest and ivreg print: the slope of two-stage least squares, one
# variance for all judges, and a chi-squared reference.
sargan <- function(a) {
  z <- cbind(model.matrix(~ factor(a$j)), a$x); one_x <- cbind(rep(1, length(a$y)), a$x)
  fit <- lm.fit(cbind(lm.fit(z, a$d)$fitted.values, one_x), a$y)
  b <- fit$coefficients; u <- a$y - a$d * b[1] - drop(one_x %*% b[-1])
  r2 <- 1 - sum(lm.fit(z, u)$residuals^2) / sum(u^2)
  pchisq(length(u) * r2, qr(z)$rank - ncol(one_x) - 1, lower.tail = FALSE)
}
one <- function(v) {
  if (v$spread != "equal") {
    a <- draw_uneven(v$spread)
    r <- suppressWarnings(iv_testjfe(a$y, a$d, a$j, x = a$x, weights = a$w, n_boot = 0, parallel = FALSE))
    return(c(p = r$p_value, sargan = if (is.null(a$w)) sargan(a) else NA))
  }
  a <- draw(v); b <- v$method == "bootstrap"
  p <- suppressWarnings(iv_testjfe(a$y, a$d, a$j, x = a$x, weights = a$w, basis_order = v$order, method = v$method, n_boot = if (b) 200 else 0, parallel = FALSE))$p_value
  c(p = p, sargan = NA)
}
run_designs(paste0("testjfe", build), designs, one, reps = 1000, seed = 6e6)
