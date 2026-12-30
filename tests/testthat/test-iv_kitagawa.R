test_that("iv_kitagawa returns an iv_test object with the right structure", {
  set.seed(1)
  n <- 200
  z <- sample(0:1, n, replace = TRUE)
  d <- rbinom(n, 1, 0.3 + 0.4 * z)
  y <- rnorm(n, mean = d)
  out <- iv_kitagawa(y, d, z, n_boot = 50, parallel = FALSE)
  expect_s3_class(out, "iv_test")
  expect_identical(out$test, "Kitagawa (2015)")
  expect_equal(out$n, n)
  expect_equal(length(out$boot_stats), 50L)
})

test_that("iv_kitagawa treatment_order = 'unordered' requires monotonicity_set", {
  set.seed(1)
  n <- 400
  z <- sample(0:2, n, replace = TRUE)
  d <- sample(0:2, n, replace = TRUE)
  y <- rnorm(n)
  expect_error(
    iv_kitagawa(y, d, z, n_boot = 19, parallel = FALSE,
                treatment_order = "unordered"),
    "monotonicity_set"
  )
})

test_that("iv_kitagawa treatment_order = 'unordered' validates column names", {
  set.seed(1)
  n <- 400
  z <- sample(0:2, n, replace = TRUE)
  d <- sample(0:2, n, replace = TRUE)
  y <- rnorm(n)
  bad_ms <- data.frame(level = 0, from = 0, to = 1)
  expect_error(
    iv_kitagawa(y, d, z, n_boot = 19, parallel = FALSE,
                treatment_order = "unordered", monotonicity_set = bad_ms),
    "columns"
  )
})

test_that("iv_kitagawa unordered + monotonicity_set runs and returns valid iv_test", {
  skip_on_cran()
  set.seed(1)
  n <- 800
  z <- sample(0:2, n, replace = TRUE)
  prop <- matrix(c(0.5, 0.3, 0.2,
                   0.3, 0.4, 0.3,
                   0.2, 0.3, 0.5), nrow = 3, byrow = TRUE)
  d <- vapply(seq_len(n), function(i) {
    sample(0:2, 1, prob = prop[z[i] + 1, ])
  }, integer(1))
  y <- rnorm(n, mean = d)
  ms <- data.frame(
    d = c(0, 1, 2),
    z_from = c(0, 0, 2),
    z_to   = c(2, 1, 0)
  )
  out <- iv_kitagawa(y, d, z, n_boot = 50, parallel = FALSE,
                     treatment_order = "unordered",
                     monotonicity_set = ms)
  expect_s3_class(out, "iv_test")
  expect_true(is.finite(out$statistic) && out$statistic >= 0)
  expect_true(is.finite(out$p_value) && out$p_value >= 0 && out$p_value <= 1)
  expect_equal(out$treatment_order, "unordered")
})

test_that("iv_kitagawa multiplier = gaussian runs and returns sensible output", {
  set.seed(1)
  n <- 300
  z <- sample(0:1, n, replace = TRUE)
  d <- rbinom(n, 1, 0.3 + 0.4 * z)
  y <- rnorm(n, mean = d)
  expect_warning(
    out <- iv_kitagawa(y, d, z, n_boot = 60, parallel = FALSE,
                       multiplier = "gaussian"),
    "deprecated"
  )
  expect_s3_class(out, "iv_test")
  expect_equal(out$multiplier, "gaussian")
})

test_that("iv_kitagawa handles ties in Y without breaking", {
  # Ties in Y arise often in applied work (rounded wages, survey
  # categories). The empirical CDF on a ties-rich support should still
  # produce a well-defined statistic and a p-value in [0, 1].
  set.seed(1)
  n <- 600
  z <- sample(0:1, n, replace = TRUE)
  d <- rbinom(n, 1, 0.3 + 0.4 * z)
  # Force 20 percent of Y values to be identical at zero.
  y <- rnorm(n, mean = d)
  y[sample.int(n, size = n %/% 5)] <- 0
  expect_equal(sum(y == 0) / n, 0.2, tolerance = 0.05)

  out <- iv_kitagawa(y, d, z, n_boot = 80, parallel = FALSE)
  expect_s3_class(out, "iv_test")
  expect_true(is.finite(out$statistic) && out$statistic >= 0)
  expect_true(is.finite(out$p_value) &&
                out$p_value >= 0 && out$p_value <= 1)
  # Stat should be robust across two seeds on the same data.
  set.seed(7); out2 <- iv_kitagawa(y, d, z, n_boot = 80, parallel = FALSE)
  expect_equal(out$statistic, out2$statistic, tolerance = 1e-10)
})

test_that("iv_kitagawa warns when smallest Z cell is tiny", {
  set.seed(1)
  # z == 0 has only 10 obs, z == 1 has 290
  z <- c(rep(0, 10), rep(1, 290))
  d <- rbinom(300, 1, 0.3 + 0.4 * z)
  y <- rnorm(300, mean = d)
  expect_warning(iv_kitagawa(y, d, z, n_boot = 30, parallel = FALSE),
                 "Z cell")
})

test_that("iv_kitagawa multiplier = mammen runs and returns sensible output", {
  set.seed(1)
  n <- 300
  z <- sample(0:1, n, replace = TRUE)
  d <- rbinom(n, 1, 0.3 + 0.4 * z)
  y <- rnorm(n, mean = d)
  expect_warning(
    out <- iv_kitagawa(y, d, z, n_boot = 60, parallel = FALSE,
                       multiplier = "mammen"),
    "deprecated"
  )
  expect_s3_class(out, "iv_test")
  expect_equal(out$multiplier, "mammen")
})

test_that("iv_kitagawa rejects continuous d with a clear message", {
  y <- rnorm(100)
  d <- rnorm(100)
  z <- sample(0:1, 100, replace = TRUE)
  # Continuous d has hundreds of unique values; validator caps at 20.
  expect_error(iv_kitagawa(y, d, z, n_boot = 19, parallel = FALSE),
               "levels")
})

test_that("iv_kitagawa dispatches Sun (2023) for multivalued D", {
  skip_on_cran()
  set.seed(1)
  n <- 500
  z <- sample(0:1, n, replace = TRUE)
  d <- vapply(z, function(zi) {
    u <- runif(1)
    pp <- if (zi == 1) c(0.2, 0.3, 0.5) else c(0.5, 0.3, 0.2)
    if (u < pp[1]) 0L else if (u < pp[1] + pp[2]) 1L else 2L
  }, integer(1))
  y <- rnorm(n, mean = d)
  out <- iv_kitagawa(y, d, z, n_boot = 50, parallel = FALSE)
  expect_identical(out$test, "Sun (2023)")
  expect_true(out$multivalued)
  expect_equal(out$n_treatment_levels, 3L)
})

test_that("ordered multivalued D does not test interior cumulative-tail events", {
  # Valid instrument moving half the sample from D = 1 to D = 2. Up to
  # 0.1.3 the D >= 1 inequality was tested and rejected here at p = 0.
  set.seed(20261222)
  n <- 2000
  z <- rbinom(n, 1, 0.5)
  mover <- rbinom(n, 1, 0.5)
  d <- ifelse(mover == 1, 1 + z, 0)
  y <- mover * (d - 1) + rnorm(n)
  out <- iv_kitagawa(y, d, z, n_boot = 99, parallel = FALSE)
  expect_gt(out$p_value, 0.05)
  if (!is.null(out$binding)) {
    expect_false(grepl(">=", out$binding$direction))
  }
})

test_that("ordered multivalued D rejects an exclusion violation at the top level", {
  set.seed(20261223)
  n <- 2000
  z <- rbinom(n, 1, 0.5)
  u <- runif(n)
  # 30% always at D = 2, 5% compliers moving 1 -> 2, the rest at 0 or 1.
  d <- ifelse(u < 0.3 + 0.05 * z, 2L, ifelse(u < 0.6, 1L, 0L))
  y <- d + 2 * z * (u < 0.3) + rnorm(n)  # Z shifts Y among always-D = 2
  out <- iv_kitagawa(y, d, z, n_boot = 99, parallel = FALSE)
  expect_lt(out$p_value, 0.05)
  expect_identical(out$binding$direction, "D = 2")
})

test_that("iv_kitagawa rejects unequal-length inputs", {
  y <- rnorm(100)
  d <- rbinom(50, 1, 0.5)
  z <- sample(0:1, 100, replace = TRUE)
  expect_error(iv_kitagawa(y, d, z, n_boot = 19, parallel = FALSE),
               "unequal lengths")
})

test_that("iv_kitagawa statistic is non-negative and p-value is in [0, 1]", {
  set.seed(1)
  n <- 200
  z <- sample(0:1, n, replace = TRUE)
  d <- rbinom(n, 1, 0.3 + 0.4 * z)
  y <- rnorm(n, mean = d)
  out <- iv_kitagawa(y, d, z, n_boot = 100, parallel = FALSE)
  expect_true(out$statistic >= 0)
  expect_true(out$p_value >= 0 && out$p_value <= 1)
})

test_that("iv_kitagawa detects a clear exclusion-restriction violation", {
  skip_on_cran()
  set.seed(2)
  n <- 1500
  z <- sample(0:1, n, replace = TRUE)
  d <- rbinom(n, 1, 0.3 + 0.4 * z)
  # Direct effect of Z on Y: large exclusion violation
  y <- rnorm(n, mean = d + 2 * z)
  out <- iv_kitagawa(y, d, z, n_boot = 300, parallel = FALSE)
  expect_true(out$p_value < 0.05)
})

test_that("iv_kitagawa binding element is populated when statistic > 0", {
  set.seed(1)
  n <- 200
  z <- sample(0:1, n, replace = TRUE)
  d <- rbinom(n, 1, 0.3 + 0.4 * z)
  y <- rnorm(n, mean = d)
  out <- iv_kitagawa(y, d, z, n_boot = 50, parallel = FALSE)
  expect_true(is.null(out$binding) || is.list(out$binding))
  if (!is.null(out$binding)) {
    expect_named(out$binding, c("z_low", "z_high", "direction", "y_lower", "y_upper"))
  }
})

test_that("iv_kitagawa runs on multilevel discrete instruments", {
  set.seed(1)
  n <- 400
  z <- sample(0:2, n, replace = TRUE)
  # First-stage increasing in z
  pd <- 0.2 + 0.2 * z
  d <- rbinom(n, 1, pd)
  y <- rnorm(n, mean = d)
  out <- iv_kitagawa(y, d, z, n_boot = 100, parallel = FALSE)
  expect_s3_class(out, "iv_test")
  expect_true(out$p_value >= 0 && out$p_value <= 1)
})

test_that("iv_kitagawa runs on card1995 with a binary treatment", {
  skip_on_cran()
  data(card1995)
  out <- iv_kitagawa(
    card1995$lwage,
    card1995$college,
    card1995$near_college,
    n_boot = 100,
    parallel = FALSE
  )
  expect_s3_class(out, "iv_test")
  expect_true(out$statistic >= 0)
})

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

test_that("the unweighted statistic is sqrt(mn / (m + n)) times the supremum", {
  set.seed(1)
  n <- 200
  z <- rbinom(n, 1, 0.4)
  d <- rbinom(n, 1, 0.3 + 0.3 * z)
  y <- pmin(pmax(round(rnorm(n, d * z)), -2), 3)
  r <- iv_kitagawa(y, d, z, weighting = "unweighted", n_boot = 19, parallel = FALSE)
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
  a <- iv_kitagawa(y, d, z, weights = keep, n_boot = 19, parallel = FALSE)
  b <- iv_kitagawa(y[1:300], d[1:300], z[1:300], n_boot = 19, parallel = FALSE)
  expect_equal(a$statistic, b$statistic, tolerance = 1e-12)
  expect_equal(a$n, 300)
})

test_that("factor treatment and instrument values are matched by name", {
  set.seed(2)
  n <- 900
  z <- sample(0:2, n, TRUE)
  k <- ifelse(runif(n) < 0.3 + 0.15 * z, 2, sample(0:1, n, TRUE))
  y <- rnorm(n)
  stat <- function(d, z, ms) {
    iv_kitagawa(y, d, z, treatment_order = "unordered", monotonicity_set = ms,
                n_boot = 19, parallel = FALSE)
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
