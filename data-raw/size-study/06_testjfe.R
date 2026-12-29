# Size of iv_testjfe() with a valid instrument: covariates that differ between
# judges (court dummies), basis_order = 2 when people sort on gains, two power
# designs, and then designs in which the variance of the outcome differs between
# courts or judges, or judges have few cases.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
source(file.path(here, "runner.R")); source(file.path(here, "package_build.R"))
g <- function(...) expand.grid(..., stringsAsFactors = FALSE)
base <- function(...) { a <- list(...); d <- list(order = 1L, x = "none", judges = 40, cases = 50, uneven = FALSE, low = .2, high = .8, levels = 2, weights = 0, sd = 1, viol = 0, method = "asymptotic")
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
  base(x = c("none", "court"), viol = .4), base(order = 2L, x = c("none", "court"), cases = 200, viol = .3))
designs$spread <- "equal"
uneven <- base(x = "", judges = 0, cases = 0)[rep(1, 18), ]
uneven$spread <- c("rates 6% big, 40% small", "rates 15% big, 40% small", "rates 30% everywhere", "rates 40% big, 6% small",
  "rates 5% to 50%, equal courts", "sd 1 big, 2 small", "sd 1 big, 2 small, 20 cases", "gains vary, 400 to 50 cases", "gains vary, 1000 to 50 cases",
  "40 judges of 50", "100 judges of 2", "100 judges of 3", "100 judges of 5", "3 judges of 50", "lognormal", "2% outcome, 50 cases",
  "2% outcome, 20 to 400 cases", "rates 6% and 40%, weights")
designs <- rbind(designs, uneven)
designs$reps <- if (build != "") 300 else ifelse(designs$spread == "equal", 1000, 2000)
draw <- function(v) {
  K <- v$judges; m <- if (v$uneven) sample(round(exp(seq(log(v$cases / 4), log(v$cases * 4), length.out = K)) / 1.55)) else rep(v$cases, K)
  j <- rep(seq_len(K), m); n <- length(j); court <- (seq_len(K) - 1) %% (K / 4) + 1
  p <- seq(v$low, v$high, length.out = K)                                  # judge k sits in court k mod K/4
  u <- runif(n); e <- rnorm(n, sd = v$sd); age <- rnorm(n)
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
  list(y = y, d = d, j = j, x = model.matrix(~ factor(cc))[, -1], w = if (!is.null(w)) rexp(n) * w[cc] + .2, df = length(court) - length(centre) - 1)
}
no_courts <- function(K, m, outcome) {
  m <- rep_len(m, K); j <- rep(seq_len(K), m); n <- length(j); d <- rbinom(n, 1, seq(.2, .8, length.out = K)[j])
  list(y = outcome(d, n), d = d, j = j, df = K - 2)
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
    "rates 6% and 40%, weights" = in_courts(court, m, ifelse(big, .06, .4), w = ifelse(big, 1, 4)))
}
# `pooled` is the p-value with one variance for all judges, as in the Sargan test.
one <- function(v) {
  if (v$spread != "equal") {
    a <- draw_uneven(v$spread)
    r <- suppressWarnings(iv_testjfe(a$y, a$d, a$j, x = a$x, weights = a$w, n_boot = 0, parallel = FALSE))
    return(c(p = r$p_value, pooled = pchisq(r$statistic, a$df, lower.tail = FALSE)))
  }
  a <- draw(v); b <- v$method == "bootstrap"
  c(p = iv_testjfe(a$y, a$d, a$j, x = a$x, weights = a$w, basis_order = v$order, method = v$method, n_boot = if (b) 200 else 0, parallel = FALSE)$p_value, pooled = NA)
}
run_designs(paste0("testjfe", build), designs, one, reps = 1000, seed = 6e6)
