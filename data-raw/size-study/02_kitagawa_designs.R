# Size and power of iv_kitagawa() itself (not the reference code) where it goes
# beyond Kitagawa (2015): more than two instrument values, ordered and
# unordered multivalued treatment, survey weights. Each design is the least
# favourable one we could think of: uneven cells, and compliers whose outcomes
# lie far from everyone else's, or no or almost no first stage.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
source(file.path(here, "runner.R")); source(file.path(here, "package_build.R"))
g <- function(...) expand.grid(..., stringsAsFactors = FALSE)
fs <- c("none", "weak", "strong")
designs <- rbind(
  g(case = "binary",    cells = "8:1:1", n = 600, first_stage = fs, weights = "none", viol = 0),
  g(case = "binary",    cells = c("1:1:1", "6:1:1:1:1"), n = 600, first_stage = "strong", weights = "none", viol = 0),
  g(case = "ordered",   cells = c("1:1", "9:1", "8:1:1"),         n = 600, first_stage = fs, weights = "none", viol = 0),
  g(case = "unordered", cells = c("1:1", "9:1"),                  n = 600, first_stage = fs, weights = "none", viol = 0),
  g(case = "binary",    cells = c("1:1", "9:1"), n = 600, first_stage = c("none", "strong"),
    weights = c("lognormal 1", "lognormal 1.5", "on outcome", "uneven in one cell"), viol = 0),
  g(case = "ordered",   cells = "9:1", n = 600, first_stage = "strong", weights = "lognormal 1", viol = 0),
  # power: the instrument moves the outcome of the always-treated directly
  g(case = c("binary", "ordered"), cells = "1:1:1", n = 600, first_stage = "strong", weights = "none", viol = c(0.4, 0.8)),
  g(case = "binary", cells = "1:1:1:1:1", n = 1500, first_stage = "strong", weights = "none", viol = c(0.4, 0.8)),
  g(case = c("ordered", "unordered"), cells = "1:1", n = 600, first_stage = "strong", weights = "none", viol = c(0.4, 0.8)),
  g(case = "binary", cells = "1:1", n = 600, first_stage = "strong", weights = c("lognormal 1", "on outcome"), viol = 0.8),
  g(case = "binary", cells = c("1:1", "9:1"), n = 600, first_stage = "strong",
    weights = c("on outcome, high", "on outcome, one cell"), viol = 0)
)
draw <- function(v) {
  p <- as.numeric(strsplit(v$cells, ":")[[1]]); K <- length(p); n <- if (startsWith(v$weights, "on outcome")) 4 * v$n else v$n
  repeat { z <- sample.int(K, n, TRUE, p) - 1L; if (min(tabulate(z + 1L, K)) >= 8) break }
  comp <- switch(v$first_stage, none = 0, weak = 0.05, strong = 0.3)
  # threshold: the instrument value from which a complier takes the higher treatment
  h <- sample.int(K - 1L, n, TRUE); moved <- z >= h; u <- runif(n)
  if (v$case == "binary") {
    ty <- 1L + (u > comp) + (u > comp + (1 - comp) / 2)          # complier, always, never
    d <- ifelse(ty == 1L, moved, ty == 2L) + 0L; l <- c(4, 0.3, 0)[ty] + 0.3 * d; top <- ty == 2L
  } else {
    stay <- sample(0:2, n, TRUE); from <- sample(c(0L, 0L, 1L), n, TRUE); to <- ifelse(from == 0L & runif(n) < 0.5, 1L, 2L)
    if (v$case == "unordered") { from <- sample(c(0L, 2L), n, TRUE); to <- 1L }   # the instrument draws people to level 1
    mv <- u < comp; d <- ifelse(mv, ifelse(moved, to, from), stay)
    l <- ifelse(mv, 4, 0.3 * stay) + 0.3 * d; top <- !mv & stay == (if (v$case == "unordered") 1L else 2L)
  }
  y <- l + rnorm(n) + v$viol * z / (K - 1) * top; w <- NULL
  if (startsWith(v$weights, "lognormal")) w <- exp(rnorm(n, sd = as.numeric(sub("lognormal ", "", v$weights))))
  if (v$weights == "uneven in one cell") w <- ifelse(z == 0, 1, exp(rnorm(n, sd = 1.2))) * ifelse(z == 0, 1, 10)
  if (startsWith(v$weights, "on outcome")) {                    # sampled with probability q(y), weight 1 / q(y)
    q <- 0.05 + 0.45 * plogis(if (v$weights == "on outcome, high") -1.5 * y else 1.5 * y)   # "high": heavy weights at high outcomes
    if (v$weights == "on outcome, one cell") q[z == 0] <- 0.25
    k <- runif(n) < q; y <- y[k]; d <- d[k]; z <- z[k]; w <- 1 / q[k]
    if (min(table(factor(z, 0:(K - 1)))) < 8) return(draw(v))
  }
  list(y = y, d = d, z = z, w = w, K = K)
}
one <- function(v) {
  a <- draw(v); ms <- if (v$case == "unordered") data.frame(d = c(0, 2, 1), z_from = c(0, 0, 1), z_to = c(1, 1, 0))
  r <- suppressWarnings(iv_kitagawa(a$y, a$d, a$z, weights = a$w, n_boot = 100, parallel = FALSE,
    treatment_order = if (v$case == "unordered") "unordered" else "ordered", monotonicity_set = ms))
  c(p = r$p_value)
}
run_designs(paste0("kitagawa_designs", build), designs, one, reps = if (build == "") 300 else 150, seed = 2e6)
