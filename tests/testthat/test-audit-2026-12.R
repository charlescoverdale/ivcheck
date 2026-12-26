# Faults found by the December 2026 audit. Each test compares with a value
# worked out here or by another package, and fails on ivcheck 0.1.3.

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

test_that("iv_kitagawa redraws rows with their weights", {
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
    i <- sample.int(n, n, replace = TRUE)
    hand_weighted(y[i], d[i], z + 1, scaled[i])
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
