# Size of iv_testjfe() with a valid instrument, for the designs its December
# 2026 fixes touch: covariates that differ between judges (court dummies), and
# basis_order = 2 when people sort on gains. Two power designs at the end.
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
designs$reps <- ifelse(designs$method == "bootstrap" | build != "", 300, 1000)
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
one <- function(v) {
  a <- draw(v); b <- v$method == "bootstrap"
  c(p = iv_testjfe(a$y, a$d, a$j, x = a$x, weights = a$w, basis_order = v$order, method = v$method, n_boot = if (b) 200 else 0, parallel = FALSE)$p_value)
}
run_designs(paste0("testjfe", build), designs, one, reps = 1000, seed = 6e6)
