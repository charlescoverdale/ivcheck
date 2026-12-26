# Faults found by the December 2026 audit. Each test compares with a value
# worked out here or by another package, and fails on ivcheck 0.1.3 unless it
# says otherwise.

# --- iv_kitagawa(): pooled bootstrap ----------------------------------------

# Kitagawa (2015) equation 2.1 for two cells, by direct counting. Columns:
# first cell has the lower first stage; second cell has.
hand_kitagawa <- function(y, d, cell, xi = 0.15, weighted = TRUE) {
  m <- sum(cell == 1)
  n <- sum(cell == 2)
  up <- dn <- 0
  g <- sort(unique(y))
  for (i in seq_along(g)) for (j in i:length(g)) for (v in 0:1) {
    hit <- y >= g[i] & y <= g[j] & d == v
    p <- mean(hit[cell == 1])
    q <- mean(hit[cell == 2])
    s <- if (weighted) {
      max(sqrt((n * p * (1 - p) + m * q * (1 - q)) / (m + n)), xi)
    } else {
      1
    }
    t <- sqrt(m * n / (m + n)) * (p - q) / s * (if (v == 1) 1 else -1)
    up <- max(up, t)
    dn <- max(dn, -t)
  }
  c(up, dn)
}

# The same with survey weights: weighted shares, and the variance of a
# weighted mean, sum(w^2 (hit - share)^2) / sum(w)^2. The floor is xi times
# the standard error of an indicator with standard deviation one.
hand_weighted <- function(y, d, cell, w, xi = 0.15) {
  one <- cell == 1
  two <- cell == 2
  up <- dn <- 0
  share <- function(hit, i) sum(w[i] * hit[i]) / sum(w[i])
  v <- function(hit, i) sum(w[i]^2 * (hit[i] - share(hit, i))^2) / sum(w[i])^2
  floor_se <- xi * sqrt(sum(w[one]^2) / sum(w[one])^2 + sum(w[two]^2) / sum(w[two])^2)
  g <- sort(unique(y))
  for (i in seq_along(g)) for (j in i:length(g)) for (level in 0:1) {
    hit <- y >= g[i] & y <= g[j] & d == level
    t <- (share(hit, one) - share(hit, two)) /
      max(sqrt(v(hit, one) + v(hit, two)), floor_se) * (if (level == 1) 1 else -1)
    up <- max(up, t)
    dn <- max(dn, -t)
  }
  c(up, dn)
}

test_that("iv_kitagawa redraws rows by weight, with weights from their own cell", {
  set.seed(12)
  n <- 150
  z <- rep(0:1, c(110, 40))
  d <- rbinom(n, 1, 0.35 + 0.3 * z)
  y <- round(rnorm(n, 0.6 * z * d))
  w <- exp(rnorm(n, 0.4 * y))
  scaled <- w / tapply(w, z, mean)[z + 1]
  expect_lt(sum(w[z == 0] * d[z == 0]) / sum(w[z == 0]),
            sum(w[z == 1] * d[z == 1]) / sum(w[z == 1]))
  observed <- hand_weighted(y, d, z + 1, w)
  draws <- t(replicate(400, {
    i <- sample.int(n, n, replace = TRUE, prob = scaled)
    v <- c(sample(scaled[z == 0], 110, TRUE), sample(scaled[z == 1], 40, TRUE))
    hand_weighted(y[i], d[i], z + 1, v)
  }))
  by_hand <- max(mean(draws[, 1] >= observed[1] - 1e-9),
                 mean(draws[, 2] >= observed[2] - 1e-9))
  r <- suppressWarnings(
    iv_kitagawa(y, d, z, weights = w, n_boot = 2000, parallel = FALSE)
  )
  expect_equal(r$statistic, observed[1], tolerance = 1e-10)
  expect_lt(abs(r$p_value - by_hand), 0.08)
})

test_that("iv_kitagawa uses the pooled bootstrap of Kitagawa (2015), Algorithm 2.1", {
  set.seed(11)
  n <- 150
  z <- rep(0:1, c(130, 20))
  d <- rbinom(n, 1, 0.35 + 0.25 * z)
  y <- round(rnorm(n, 0.6 * z * d))
  observed <- hand_kitagawa(y, d, z + 1)
  draws <- t(replicate(400, {
    i <- sample.int(n, n, replace = TRUE)
    hand_kitagawa(y[i], d[i], z + 1)
  }))
  by_hand <- max(mean(draws[, 1] >= observed[1] - 1e-9),
                 mean(draws[, 2] >= observed[2] - 1e-9))
  r <- suppressWarnings(iv_kitagawa(y, d, z, n_boot = 2000, parallel = FALSE))
  expect_equal(r$statistic, observed[1], tolerance = 1e-10)
  expect_lt(abs(r$p_value - by_hand), 0.08)
  expect_identical(r$bootstrap, "pooled")
})

test_that("iv_kitagawa holds its size when one instrument cell is small", {
  skip_on_cran()
  p <- vapply(1:60, function(s) {
    set.seed(s)
    z <- sample(rep(0:1, c(540, 60)))
    iv_kitagawa(rnorm(600), rbinom(600, 1, 0.5), z, n_boot = 100,
                parallel = FALSE)$p_value
  }, numeric(1))
  # 5% test. Up to version 0.1.3 about a third of these were rejected.
  expect_lte(mean(p < 0.05), 0.12)
})

test_that("iv_kitagawa holds its size when only one cell has uneven weights", {
  skip_on_cran()
  p <- vapply(1:60, function(s) {
    set.seed(s)
    n <- 400
    z <- rep(0:1, each = n / 2)
    type <- sample(3, n, TRUE, c(0.3, 0.35, 0.35))
    d <- ifelse(type == 1, z, type == 2)
    y <- rnorm(n, c(4, 0, 0)[type])
    w <- ifelse(z == 0, 1, exp(rnorm(n, sd = 1.2)))
    suppressWarnings(
      iv_kitagawa(y, d, z, weights = w, n_boot = 100, parallel = FALSE)
    )$p_value
  }, numeric(1))
  # Not an audit finding. Redrawing rows together with their weights, which
  # mixes the weights of the two cells, rejected 15% in a design like this.
  expect_lte(mean(p < 0.05), 0.12)
})

test_that("a weak first stage estimated the wrong way round is not a violation", {
  # 5% compliers with high outcomes, and a sample in which the first stage
  # comes out reversed.
  for (s in 1:200) {
    set.seed(s)
    n <- 600
    z <- rep(0:1, each = n / 2)
    type <- sample(3, n, TRUE, c(0.45, 0.5, 0.05))
    d <- ifelse(type == 1, 1, ifelse(type == 2, 0, z))
    if (mean(d[z == 1]) < mean(d[z == 0]) - 0.02) break
  }
  y <- c(0.3, 0, 4)[type] + rnorm(n)
  r <- iv_kitagawa(y, d, z, n_boot = 500, parallel = FALSE)
  expect_gt(r$p_value, 0.05)
  expect_true(r$reversed)
  expect_identical(r$binding$z_high, 1)
})

test_that("the old multiplier bootstrap still runs, with a warning", {
  set.seed(1)
  z <- rep(0:1, 100)
  expect_warning(
    r <- iv_kitagawa(rnorm(200), rbinom(200, 1, 0.5), z, n_boot = 20,
                     multiplier = "mammen", parallel = FALSE),
    "deprecated"
  )
  expect_identical(r$multiplier, "mammen")
  expect_length(r$boot_stats, 20)
})

test_that("the unweighted statistic is sqrt(mn / (m + n)) times the supremum", {
  set.seed(1)
  n <- 200
  z <- rbinom(n, 1, 0.4)
  d <- rbinom(n, 1, 0.3 + 0.3 * z)
  y <- pmin(pmax(round(rnorm(n, d * z)), -2), 3)
  r <- iv_kitagawa(y, d, z, weighting = "unweighted", n_boot = 5, parallel = FALSE)
  expect_equal(r$statistic, hand_kitagawa(y, d, z + 1, weighted = FALSE)[1],
               tolerance = 1e-10)
})

test_that("rows with zero weight count for nothing", {
  set.seed(2)
  n <- 400
  z <- rbinom(n, 1, 0.5)
  d <- rbinom(n, 1, 0.3 + 0.3 * z)
  y <- round(rnorm(n, d))
  keep <- rep(1:0, c(300, 100))
  a <- iv_kitagawa(y, d, z, weights = keep, n_boot = 5, parallel = FALSE)
  b <- iv_kitagawa(y[1:300], d[1:300], z[1:300], n_boot = 5, parallel = FALSE)
  expect_equal(a$statistic, b$statistic, tolerance = 1e-12)
  expect_equal(a$n, 300)
})

# --- Factor levels ----------------------------------------------------------

test_that("factor treatment and instrument values are matched by name", {
  set.seed(2)
  n <- 900
  z <- sample(0:2, n, TRUE)
  k <- ifelse(runif(n) < 0.3 + 0.15 * z, 2, sample(0:1, n, TRUE))
  y <- rnorm(n)
  stat <- function(d, z, ms) {
    iv_kitagawa(y, d, z, treatment_order = "unordered", monotonicity_set = ms,
                n_boot = 5, parallel = FALSE)
  }
  numeric_codes <- stat(k, z, data.frame(d = 1, z_from = 1, z_to = 2))
  named <- stat(
    factor(c("a", "b", "c")[k + 1], levels = c("unused", "a", "b", "c")),
    factor(c("low", "mid", "high")[z + 1], levels = c("low", "mid", "high")),
    data.frame(d = "b", z_from = "mid", z_to = "high")
  )
  expect_equal(named$statistic, numeric_codes$statistic, tolerance = 1e-12)
  expect_identical(named$binding$z_from, "mid")
  expect_equal(stat(k, factor(z), data.frame(d = 1, z_from = 1, z_to = 2))$statistic,
               numeric_codes$statistic, tolerance = 1e-12)
})

test_that("judges keep their names in the output", {
  set.seed(1)
  n <- 3000
  judge <- sample.int(12, n, TRUE)
  d <- rbinom(n, 1, 0.2 + 0.04 * judge)
  y <- rnorm(n, d) + 0.6 * (judge == 7)
  a <- iv_testjfe(y, d, factor(judge + 100), n_boot = 0)
  expect_identical(a$binding$judge, "107")
  expect_true("107" %in% rownames(a$pairwise_late))
  b <- iv_testjfe(y, d, judge + 100, n_boot = 0)
  expect_identical(b$binding$judge, 107)
})

# --- iv_testjfe() -----------------------------------------------------------

test_that("iv_testjfe with court dummies is the Sargan test with the right df", {
  skip_if_not_installed("ivreg")
  set.seed(3)
  n <- 1500
  court <- sample.int(5, n, TRUE)
  judge <- (court - 1) * 4 + sample.int(4, n, TRUE)
  d <- rbinom(n, 1, plogis(-1 + 0.08 * judge))
  y <- rnorm(n, d + 0.3 * court)
  x <- stats::model.matrix(~ factor(court))[, -1]
  r <- iv_testjfe(y, d, judge, x = x, n_boot = 0)

  f <- suppressWarnings(ivreg::ivreg(y ~ d + factor(court) | factor(judge)))
  sargan <- suppressWarnings(summary(f, diagnostics = TRUE))$diagnostics["Sargan", ]
  u <- stats::residuals(f)
  within <- sum(stats::residuals(stats::lm(u ~ factor(judge)))^2) / (n - 20)
  # ivreg divides by the mean squared residual, iv_testjfe by the variance
  # within judges. 20 judges, 5 courts, 1 slope: 14 degrees of freedom.
  stat <- sargan[["statistic"]] * mean(u^2) / within
  expect_equal(r$statistic, stat, tolerance = 1e-8)
  expect_equal(r$p_value, stats::pchisq(stat, 14, lower.tail = FALSE),
               tolerance = 1e-8)
  expect_equal(r$coef[["slope"]], stats::coef(f)[["d"]], tolerance = 1e-8)
})

test_that("iv_testjfe stops when covariates leave nothing to test", {
  judge <- rep(1:6, each = 50)
  x <- stats::model.matrix(~ factor(judge))[, 2:5]
  set.seed(1)
  expect_error(
    iv_testjfe(rnorm(300), rbinom(300, 1, 0.1 * judge), judge, x = x, n_boot = 0),
    "degrees of freedom"
  )
})

test_that("basis_order = 2 uses the slope at each judge's propensity", {
  set.seed(4)
  k <- 20
  judge <- rep(seq_len(k), each = 200)
  u <- runif(length(judge))
  d <- as.numeric(u <= seq(0.65, 0.95, length.out = k)[judge])
  y <- rnorm(length(judge), sd = 0.5) + d * (2 - 3 * u)

  p <- as.numeric(tapply(d, judge, mean))
  mu <- as.numeric(tapply(y, judge, mean))
  first <- stats::lm(mu ~ p + I(p^2))
  slope <- stats::coef(first)[[2]] + 2 * stats::coef(first)[[3]] * p
  v <- as.numeric(tapply(y - slope[judge] * d, judge, stats::var))
  v <- stats::fitted(stats::lm(v ~ p + I(p^2)))
  second <- stats::lm(mu ~ p + I(p^2), weights = 200 / v)
  stat <- sum(200 / v * stats::residuals(second)^2)

  r <- iv_testjfe(y, d, judge, basis_order = 2, n_boot = 0)
  expect_equal(r$statistic, stat, tolerance = 1e-8)
  expect_equal(r$p_value, stats::pchisq(stat, k - 3, lower.tail = FALSE),
               tolerance = 1e-8)
})

test_that("iv_testjfe leaves out judges whose cases all have zero weight", {
  set.seed(1)
  n <- 900
  j <- sample.int(9, n, TRUE)
  d <- rbinom(n, 1, 0.2 + 0.06 * j)
  y <- rnorm(n, d)
  w <- ifelse(j == 4, 0, runif(n))
  keep <- j != 4
  a <- iv_testjfe(y, d, j, weights = w, n_boot = 0)
  b <- iv_testjfe(y[keep], d[keep], j[keep], weights = w[keep], n_boot = 0)
  expect_equal(a$statistic, b$statistic)
  expect_equal(a$p_value, b$p_value)
  expect_equal(a$n_judges, 8L)
})

# --- Fitted models ----------------------------------------------------------

model_data <- function(n = 1200) {
  set.seed(2)
  j <- sample.int(6, n, TRUE)
  d <- rbinom(n, 1, 0.2 + 0.08 * j)
  w <- ifelse(j == 3, sample(c(0.1, 5), n, TRUE), 1)
  data.frame(y = rnorm(n, d) + 0.5 * (j == 3) * (w > 1), d, j, w,
             jf = factor(j + 100), z = as.integer(j > 3), dl = d == 1,
             court = factor(sample(letters[1:3], n, TRUE)))
}

test_that("weights in a fitted model are used", {
  skip_if_not_installed("fixest")
  skip_if_not_installed("ivreg")
  df <- model_data()
  by_hand <- iv_testjfe(df$y, df$d, df$j, weights = df$w, n_boot = 0)$p_value
  f <- fixest::feols(y ~ 1 | d ~ j, df, weights = ~w)
  i <- ivreg::ivreg(y ~ d | j, data = df, weights = w)
  expect_equal(iv_testjfe(f, n_boot = 0)$p_value, by_hand)
  expect_equal(iv_testjfe(i, n_boot = 0)$p_value, by_hand)
  k <- iv_kitagawa(df$y, df$d, df$j, weights = df$w, n_boot = 5, parallel = FALSE)
  expect_equal(iv_kitagawa(f, n_boot = 5, parallel = FALSE)$statistic, k$statistic)
})

test_that("a data frame changed after the fit stops the test", {
  skip_if_not_installed("fixest")
  df <- model_data()
  m <- fixest::feols(y ~ 1 | d ~ j, df)
  before <- iv_testjfe(m, n_boot = 0)$p_value
  df$y <- rnorm(nrow(df))
  expect_equal(iv_testjfe(m, n_boot = 0)$p_value, before)
  df$j <- rev(df$j)
  expect_error(iv_testjfe(m, n_boot = 0), "Could not recover the data")
})

test_that("judge models with factor instruments and dummies are tested", {
  skip_if_not_installed("fixest")
  skip_if_not_installed("ivreg")
  df <- model_data()
  p <- iv_testjfe(df$y, df$d, df$j, n_boot = 0)$p_value
  expect_equal(iv_testjfe(df$y, df$d, model.matrix(~ 0 + jf, df), n_boot = 0)$p_value, p)
  f <- iv_testjfe(fixest::feols(y ~ 1 | d ~ jf, df), n_boot = 0)
  expect_equal(f$p_value, p)
  expect_true(f$binding$judge %in% levels(df$jf))
  expect_equal(iv_testjfe(fixest::feols(y ~ 1 | d ~ i(j), df), n_boot = 0)$p_value, p)
  expect_equal(iv_testjfe(ivreg::ivreg(y ~ d | jf, data = df), n_boot = 0)$p_value, p)
  r <- iv_kitagawa(ivreg::ivreg(y ~ dl | z, data = df), n_boot = 5, parallel = FALSE)
  expect_equal(r$statistic,
               iv_kitagawa(df$y, df$d, df$z, n_boot = 5, parallel = FALSE)$statistic)
  controls <- ivreg::ivreg(y ~ d + court | jf + court, data = df)
  expect_equal(
    iv_testjfe(controls, n_boot = 0)$p_value,
    iv_testjfe(df$y, df$d, df$j, x = model.matrix(~ court, df)[, -1], n_boot = 0)$p_value
  )
})

test_that("iv_check gives the real reason a model cannot be tested", {
  skip_if_not_installed("fixest")
  df <- model_data()
  m <- fixest::feols(y ~ 1 | court | d ~ z, df)
  msg <- tryCatch(iv_check(m), error = function(e) {
    paste(conditionMessage(e), conditionMessage(e$parent))
  })
  expect_match(msg, "fixed effects")
  expect_no_match(msg, "not appear to be an IV model")
})

# --- iv_power(), seeds, data --------------------------------------------

test_that("iv_power keeps the observed instrument cells", {
  set.seed(30)
  z <- sample(rep(0:1, c(180, 20)))
  d <- rbinom(200, 1, 0.4 + 0.2 * z)
  sizes <- NULL
  local_mocked_bindings(iv_kitagawa = function(object, d, z, ...) {
    sizes <<- c(sizes, sum(z == 1))
    list(p_value = 1)
  })
  iv_power(rnorm(200, d), d, z, n_sims = 10, delta_grid = 0, parallel = FALSE)
  expect_identical(unique(sizes), 20L)
})

test_that("card1995$married is a 0/1 indicator", {
  # wooldridge::card codes married from 1 to 6, with 2144 ones and 7 NAs
  # among 3010 rows. Its help page describes married as 1 if married.
  expect_true(all(card1995$married %in% c(0:1, NA)))
  expect_identical(sum(is.na(card1995$married)), 7L)
  expect_identical(sum(card1995$married, na.rm = TRUE), 2144L)
})

test_that("set.seed() reproduces p-values with parallel = TRUE", {
  skip_on_cran()
  skip_on_os("windows")
  set.seed(5)
  n <- 300
  z <- rbinom(n, 1, 0.5)
  d <- rbinom(n, 1, 0.5)
  y <- rnorm(n)
  judge <- sample.int(5, n, TRUE)
  twice <- function(f) {
    set.seed(1)
    a <- f()$boot_stats
    set.seed(1)
    expect_identical(a, f()$boot_stats)
  }
  twice(function() iv_kitagawa(y, d, z, n_boot = 100, parallel = TRUE))
  twice(function() iv_testjfe(y, d, judge, n_boot = 100, parallel = TRUE))
})

# --- iv_mw() with a covariate -----------------------------------------------

test_that("arguments a test does not have are reported", {
  z <- rep(0:1, 50)
  set.seed(1)
  y <- rnorm(100)
  d <- rbinom(100, 1, 0.5)
  expect_warning(iv_kitagawa(y, d, z, x = y, n_boot = 5, parallel = FALSE), "x")
  expect_warning(iv_mw(y, d, z, n_bins = 4, n_boot = 5, parallel = FALSE), "n_bins")
})

test_that("iv_mw uses the weights of a fitted model", {
  skip_if_not_installed("ivreg")
  df <- model_data()
  i <- ivreg::ivreg(y ~ d | j, data = df, weights = w)
  k <- iv_kitagawa(df$y, df$d, df$j, weights = df$w, n_boot = 5, parallel = FALSE)
  expect_equal(iv_mw(i, n_boot = 5, parallel = FALSE)$statistic, k$statistic)
})

test_that("iv_mw with x does not depend on the sign of y or the units of x", {
  set.seed(5)
  n <- 500
  x <- rnorm(n)
  z <- rbinom(n, 1, 0.5)
  d <- rbinom(n, 1, 0.3 + 0.3 * z)
  y <- rnorm(n, d)
  test <- function(y, x) {
    set.seed(1)
    iv_mw(y, d, z, x = x, n_boot = 60, parallel = FALSE)
  }
  base <- test(y, x)
  expect_equal(test(-y, x)$statistic, base$statistic, tolerance = 1e-8)
  expect_equal(test(-y, x)$p_value, base$p_value)
  expect_equal(test(y, 50000 + 15000 * x)$statistic, base$statistic, tolerance = 1e-6)
  expect_equal(test(y, 50000 + 15000 * x)$p_value, base$p_value)
  year <- sample(2000:2020, n, TRUE)
  expect_equal(test(y, year)$statistic, test(y, year - 2010)$statistic, tolerance = 1e-6)
})

test_that("an irrelevant covariate does not hide a violation", {
  # Z lowers the outcome of the always-treated, so high outcomes among the
  # treated become rarer. Lower half-lines of Y do not show that.
  set.seed(8)
  n <- 1000
  z <- rbinom(n, 1, 0.5)
  type <- sample(3, n, TRUE)
  d <- ifelse(type == 1, 1, ifelse(type == 2, 0, z))
  y <- rnorm(n, ifelse(type == 1, -1.5 * z, ifelse(type == 2, 0, -3)))
  noise <- rnorm(n)
  p <- function(y, ...) iv_mw(y, d, z, n_boot = 100, parallel = FALSE, ...)$p_value
  expect_lt(p(y), 0.05)
  expect_lt(p(y, x = noise), 0.05)
  expect_lt(p(-y, x = noise), 0.05)
})

test_that("iv_mw with x holds its size when one instrument cell is small", {
  skip_on_cran()
  p <- vapply(1:40, function(s) {
    set.seed(s)
    x <- rnorm(500)
    z <- sample(rep(0:1, c(450, 50)))
    iv_mw(rnorm(500), rbinom(500, 1, 0.5), z, x = x, n_boot = 60,
          y_grid_size = 12, parallel = FALSE)$p_value
  }, numeric(1))
  # 5% test. Up to version 0.1.3 about half of these were rejected.
  expect_lte(mean(p < 0.05), 0.15)
})

test_that("iv_mw explains covariates it cannot use", {
  z <- rep(0:1, 50)
  set.seed(1)
  d <- rbinom(100, 1, 0.5)
  y <- rnorm(100)
  expect_error(iv_mw(y, d, z, x = rep(1, 100)), "constant")
  # Two values are enough. The instrument must vary among rows with the same x.
  expect_no_error(iv_mw(y, d, z, x = rep(0:1, each = 50), n_boot = 20, parallel = FALSE))
  expect_error(iv_mw(y, d, z, x = z), "similar `x`")
})

test_that("a constant outcome is not rejected by iv_testjfe()", {
  # Rounding error over rounding error gave p = 1e-10
  set.seed(1)
  j <- sample(5, 400, replace = TRUE)
  d <- rbinom(400, 1, 0.1 + 0.15 * j)
  r <- iv_testjfe(rep(1, 400), d, j, n_boot = 0, parallel = FALSE)
  expect_identical(c(r$statistic, r$p_value), c(0, 1))
  exact <- iv_testjfe(3 + 2 * d, d, j, n_boot = 0, parallel = FALSE)
  expect_identical(exact$p_value, 1)
  # No noise, but judges differ: the null is certainly false
  off <- iv_testjfe(3 + 2 * d + (j == 3), d, j, n_boot = 20, parallel = FALSE)
  expect_lt(off$p_value, 1e-10)
  expect_identical(off$p_value_bootstrap, 0)
})

test_that("judges and instruments can be named by text or be logical", {
  set.seed(1)
  j <- sample(6, 600, replace = TRUE)
  d <- rbinom(600, 1, 0.1 + 0.1 * j)
  y <- d + rnorm(600)
  a <- iv_testjfe(y, d, j, n_boot = 0, parallel = FALSE)
  b <- iv_testjfe(y, d, paste("Judge", LETTERS[j]), n_boot = 0, parallel = FALSE)
  expect_equal(b$statistic, a$statistic)
  expect_identical(b$binding$judge, paste("Judge", LETTERS[a$binding$judge]))
  z <- j > 3
  expect_identical(iv_kitagawa(y, d, z, n_boot = 0)$statistic,
                   iv_kitagawa(y, d, as.numeric(z), n_boot = 0)$statistic)
})

test_that("infinite values and impossible settings stop with a clear message", {
  set.seed(1)
  z <- rep(0:1, 50)
  d <- rbinom(100, 1, 0.3 + 0.4 * z)
  y <- rnorm(100)
  bad <- replace(y, 1, -Inf)
  expect_error(iv_kitagawa(bad, d, z), "infinite")
  expect_error(iv_mw(y, d, z, x = bad), "infinite")
  expect_error(iv_testjfe(bad, d, rep(1:5, 20)), "infinite")
  expect_error(iv_kitagawa(y, d, z, n_boot = -5), "n_boot")
  expect_error(iv_kitagawa(y, d, z, n_boot = NA), "n_boot")
  expect_error(iv_kitagawa(y, d, z, alpha = 5), "alpha")
  expect_error(iv_kitagawa(y, d, z, se_floor = 0), "se_floor")
  expect_error(iv_mw(y, d, z, x = y, y_grid_size = 0), "y_grid_size")
  expect_error(iv_mw(y, d, z, x = y, adaptive = NA), "adaptive")
  expect_error(iv_testjfe(y, d, rep(1:5, 20), alpha = "a"), "alpha")
  expect_error(iv_power(y, d, z, n_sims = 0), "n_sims")
  expect_identical(iv_kitagawa(y, d, z, n_boot = 0)$p_value, NA_real_)
})

test_that("the Kitagawa statistic is equation 2.1, written out", {
  set.seed(4)
  z <- rbinom(120, 1, 0.3)
  d <- rbinom(120, 1, 0.2 + 0.4 * z)
  y <- sample(6, 120, replace = TRUE) + z * d
  m <- sum(z)
  n <- sum(1 - z)
  largest <- 0
  ends <- c(-Inf, sort(unique(y)))
  for (i in seq_along(ends)) for (k in seq_along(ends)) if (i < k) for (treated in 0:1) {
    event <- y > ends[i] & y <= ends[k] & d == treated
    p <- mean(event[z == 1])
    q <- mean(event[z == 0])
    sigma <- sqrt(n / (m + n) * p * (1 - p) + m / (m + n) * q * (1 - q))
    gap <- if (treated == 1) q - p else p - q
    largest <- max(largest, sqrt(m * n / (m + n)) * gap / max(0.15, sigma))
  }
  expect_equal(iv_kitagawa(y, d, z, n_boot = 0)$statistic, largest)
})

test_that("iv_mw(x = ) keeps its size in designs that broke a polynomial", {
  # The instrument and the outcome go up and down with x together. Valid given x.
  # Drawing z from a logit on a cubic rejected 92% of the first at the 5% level,
  # and comparing cubic fits rejected up to 14% of the others.
  skip_on_cran()
  designs <- list(
    few = function() {
      x <- sample(5, 400, replace = TRUE)
      list(x = x, share = c(0.1, 0.7, 0.2, 0.8, 0.15)[x], shift = 3 * (x == 3))
    },
    wave = function() {
      x <- runif(400, -2, 2)
      list(x = x, share = plogis(-0.5 + 2 * sin(6 * x)), shift = 3 * sin(6 * x))
    },
    steep = function() {
      x <- rnorm(400)
      list(x = x, share = plogis(2 * x), shift = 5 * x)
    }
  )
  for (design in names(designs)) {
    p <- vapply(1:60, function(s) {
      set.seed(s)
      a <- designs[[design]]()
      z <- rbinom(400, 1, a$share)
      d <- rbinom(400, 1, 0.3 + 0.3 * z)
      y <- a$shift + d + rnorm(400, sd = 0.5)
      iv_mw(y, d, z, x = a$x, n_boot = 100, parallel = FALSE)$p_value
    }, numeric(1))
    expect_lte(mean(p < 0.05), 0.1, label = paste("Size with", design))
  }
})

test_that("the statistic given x is the definition, written out", {
  # Every interval, treatment status and window of x, by hand
  by_hand <- function(y, d, hi, x, n_cuts) {
    o <- order(x, y, d)
    y <- y[o]; d <- d[o]; hi <- hi[o]; x <- x[o]
    centre <- ivcheck:::mw_centre(y, d, x)
    r <- y - ifelse(d == 1, centre[, 2], centre[, 1])
    cuts <- c(-Inf, ivcheck:::symmetric_cuts(r, n_cuts), Inf)
    stratum <- ivcheck:::mw_strata(x, 5)
    block <- ivcheck:::mw_blocks(tabulate(stratum))
    windows <- ivcheck:::mw_windows(max(block))
    out <- numeric(0)
    for (w in seq_len(nrow(windows))) for (treated in 0:1) {
      for (b in 2:length(cuts)) for (a in seq_len(b - 1)) {
        total <- variance <- lowest <- 0
        for (k in which(block >= windows[w, 1] & block <= windows[w, 2])) {
          i <- stratum == k
          event <- r[i] > cuts[a] & r[i] <= cuts[b] & d[i] == treated
          n <- sum(i)
          n1 <- sum(hi[i])
          weight <- n1 * (n - n1) / n
          if (weight == 0) next
          total <- total + weight * (mean(event[!hi[i]]) - mean(event[hi[i]]))
          # Hypergeometric variance of the count in one cell
          variance <- variance + weight * sum(event) * (n - sum(event)) / (n * (n - 1))
          lowest <- lowest + weight * 0.15^2
        }
        sign <- if (treated == 1) 1 else -1
        out <- c(out, if (lowest > 0) sign * total / sqrt(max(variance, lowest)) else 0)
      }
    }
    out
  }
  shapes <- list(function(n) rnorm(n), function(n) sample(5, n, TRUE), function(n) round(rexp(n), 1),
                 function(n) rep(1:2, length.out = n))
  for (s in seq_along(shapes)) {
    set.seed(s)
    n <- c(90, 150, 120, 61)[s]
    x <- shapes[[s]](n)
    z <- rbinom(n, 1, plogis(x - mean(x)))
    d <- rbinom(n, 1, 0.3 + 0.4 * z)
    y <- x^2 + d + rnorm(n)
    if (s == 3) y <- round(y)
    setup <- ivcheck:::mw_setup(y, d, z == 1, x, 5L, 0.15, 5L)
    expected <- by_hand(y, d, z == 1, x, 5L)
    expect_equal(as.vector(setup$xi(setup$is_hi)), expected)
    r <- suppressWarnings(iv_mw(y, d, z, x = x, y_grid_size = 5, n_boot = 0))
    expect_equal(r$statistic, max(0, if (r$reversed) -expected else expected))
  }
})

test_that("the shuffled statistic has the variance it is divided by", {
  set.seed(1)
  n <- 400
  x <- rnorm(n)
  z <- rbinom(n, 1, plogis(x))
  d <- rbinom(n, 1, 0.5)
  s <- ivcheck:::mw_setup(x + rnorm(n), d, z == 1, x, 6L, 0.15, 5L)
  draws <- replicate(4000, s$xi(s$is_hi[order(s$stratum, runif(n))]))
  sd <- apply(draws, 1, stats::sd)
  # One or less: less where the floor applies
  expect_lt(max(sd), 1.06)
  expect_gt(max(sd), 0.97)
  expect_lt(max(abs(rowMeans(draws))), 0.08)
  # Shuffling never moves the instrument between strata
  new <- s$is_hi[order(s$stratum, runif(n))]
  expect_identical(tapply(new, s$stratum, sum), tapply(s$is_hi, s$stratum, sum))
})

test_that("strata keep equal values of x together", {
  expect_equal(ivcheck:::mw_strata(1:12, 5), rep(1:2, c(5, 7)))
  expect_equal(ivcheck:::mw_strata(rep(1:3, c(2, 9, 5)), 5), rep(1:2, c(11, 5)))
  expect_equal(ivcheck:::mw_strata(rep(1, 8), 5), rep(1L, 8))
  expect_equal(ivcheck:::mw_strata(1:3, 5), rep(1L, 3))
  windows <- ivcheck:::mw_windows(8L)
  expect_equal(unname(windows[1, ]), c(1, 8))
  expect_setequal(windows[, 2] - windows[, 1] + 1, c(8, 4, 2, 1))
})

test_that("iv_mw(x = ) does not depend on units, sign or row order", {
  set.seed(2)
  n <- 400
  x <- rexp(n)
  z <- rbinom(n, 1, plogis(x - 1))
  d <- rbinom(n, 1, 0.3 + 0.4 * z)
  y <- 2 * x + d + 1.5 * z * (x > 1) + rnorm(n)
  stat <- function(...) iv_mw(..., n_boot = 0)$statistic
  first <- stat(y, d, z, x = x)
  expect_equal(stat(-y, d, z, x = x), first)
  expect_equal(stat(10 + 5 * y, d, z, x = 1e6 * x - 3), first, tolerance = 1e-6)
  o <- sample(n)
  expect_equal(stat(y[o], d[o], z[o], x = x[o]), first)
  # The violation is where it was put
  b <- iv_mw(y, d, z, x = x, n_boot = 0)$binding
  expect_equal(c(b$z_low, b$z_high), 0:1)
  expect_gte(b$x_upper, 1)
  expect_true(b$x_lower <= b$x && b$x <= b$x_upper && b$y_lower < b$y_upper)
})

test_that("the old settings of iv_mw() are ignored with a warning", {
  set.seed(3)
  z <- rep(0:1, 50)
  d <- rbinom(100, 1, 0.3 + 0.4 * z)
  y <- rnorm(100)
  x <- rnorm(100)
  plain <- iv_mw(y, d, z, x = x, n_boot = 0)
  expect_warning(r <- iv_mw(y, d, z, x = x, basis_order = "auto", x_grid_size = 6, n_boot = 0),
                 "basis_order.*x_grid_size.*no longer used")
  expect_equal(r$statistic, plain$statistic)
})

test_that("iv_mw(x = ) says when hardly any rows can be compared", {
  set.seed(4)
  x <- sort(rnorm(300))
  z <- as.integer(seq_along(x) > 150)
  z[145:155] <- rep(0:1, length.out = 11)
  d <- rbinom(300, 1, 0.3 + 0.4 * z)
  expect_warning(iv_mw(rnorm(300), d, z, x = x, n_boot = 20, parallel = FALSE), "similar `x`")
})
