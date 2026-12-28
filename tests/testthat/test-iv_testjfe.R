test_that("iv_testjfe returns an iv_test object with the right structure", {
  set.seed(1)
  n <- 500
  judge <- sample.int(10, n, replace = TRUE)
  d <- rbinom(n, 1, 0.3 + 0.02 * judge)
  y <- rnorm(n, mean = d)
  out <- iv_testjfe(y, d, judge, n_boot = 50, parallel = FALSE)
  expect_s3_class(out, "iv_test")
  expect_identical(out$test, "Frandsen-Lefgren-Leslie (2023)")
  expect_equal(out$n_judges, 10L)
  expect_named(out$coef, c("intercept", "slope"))
})

test_that("iv_testjfe basis_order > 1 uses polynomial basis and adjusts df", {
  set.seed(1)
  K <- 15
  n_per <- 150
  judge <- rep(seq_len(K), each = n_per)
  p_j <- seq(0.2, 0.8, length.out = K)
  d <- rbinom(length(judge), 1, p_j[judge])
  y <- rnorm(length(judge), mean = d)
  r1 <- iv_testjfe(y, d, judge, n_boot = 30, parallel = FALSE,
                   basis_order = 1L)
  r2 <- iv_testjfe(y, d, judge, n_boot = 30, parallel = FALSE,
                   basis_order = 2L)
  r3 <- iv_testjfe(y, d, judge, n_boot = 30, parallel = FALSE,
                   basis_order = 3L)
  expect_equal(r1$basis_order, 1L)
  expect_equal(r2$basis_order, 2L)
  expect_equal(r3$basis_order, 3L)
  expect_true("slope" %in% names(r1$coef))
  expect_true(all(c("delta_p1", "delta_p2") %in% names(r2$coef)))
  expect_true(all(c("delta_p1", "delta_p2", "delta_p3") %in% names(r3$coef)))
})

test_that("iv_testjfe basis_order must be a positive integer", {
  set.seed(1)
  j <- sample(1:10, 200, replace = TRUE)
  d <- rbinom(200, 1, 0.5)
  y <- rnorm(200)
  expect_error(iv_testjfe(y, d, j, basis_order = "banana",
                          n_boot = 10, parallel = FALSE),
               "positive integer")
  expect_error(iv_testjfe(y, d, j, basis_order = 1.5,
                          n_boot = 10, parallel = FALSE),
               "positive integer")
})

test_that("iv_testjfe basis_order > 1 aborts for multivalued D", {
  set.seed(1)
  j <- sample(1:10, 300, replace = TRUE)
  d <- sample(0:2, 300, replace = TRUE)
  y <- rnorm(300)
  expect_error(iv_testjfe(y, d, j, basis_order = 2L,
                          n_boot = 10, parallel = FALSE),
               "binary")
})

test_that("iv_testjfe requires at least three judges", {
  set.seed(1)
  n <- 100
  judge <- sample(1:2, n, replace = TRUE)
  d <- rbinom(n, 1, 0.4)
  y <- rnorm(n)
  expect_error(iv_testjfe(y, d, judge, n_boot = 10, parallel = FALSE),
               "at least three")
})

test_that("iv_testjfe null distribution is approximately chi^2_{K-2}", {
  skip_on_cran()
  K <- 20
  stats <- numeric(60)
  p_by_j <- 0.3 + 0.02 * seq_len(K)
  for (s in seq_along(stats)) {
    set.seed(1000 + s)
    n <- 2000
    judge <- sample.int(K, n, replace = TRUE)
    d <- rbinom(n, 1, p_by_j[judge])
    y <- rnorm(n, mean = d)
    r <- iv_testjfe(y, d, judge, n_boot = 10, parallel = FALSE)
    stats[s] <- r$statistic
  }
  # Under chi^2_{K-2 = 18}, mean ~ 18 and sd ~ 6. Allow generous slack.
  expect_gt(mean(stats), 14)
  expect_lt(mean(stats), 22)
})

test_that("iv_testjfe rejects a large exclusion violation", {
  skip_on_cran()
  set.seed(2)
  K <- 20
  n <- 3000
  judge <- sample.int(K, n, replace = TRUE)
  p_by_j <- 0.3 + 0.02 * seq_len(K)
  d <- rbinom(n, 1, p_by_j[judge])
  # Strong non-linear judge effect on Y
  y <- rnorm(n, mean = d + 1.5 * sin(judge * 0.5))
  out <- iv_testjfe(y, d, judge, n_boot = 10, parallel = FALSE)
  expect_lt(out$p_value, 0.05)
})

test_that("iv_testjfe handles multivalued treatment", {
  set.seed(1)
  K <- 12
  n <- 2000
  judge <- sample.int(K, n, replace = TRUE)
  # Multivalued D: 0, 1, 2
  d <- vapply(judge, function(j) {
    u <- runif(1)
    p_hi <- 0.1 + 0.03 * j
    p_md <- 0.4
    if (u < p_hi) 2L else if (u < p_hi + p_md) 1L else 0L
  }, integer(1))
  y <- rnorm(n, mean = d)
  out <- iv_testjfe(y, d, judge, n_boot = 30, parallel = FALSE)
  expect_s3_class(out, "iv_test")
  expect_equal(out$n_treatment_levels, 3L)
  expect_null(out$pairwise_late)
  expect_null(out$worst_pair)
  expect_named(out$coef, c("intercept", "beta_d1", "beta_d2"))
  expect_true(is.finite(out$p_value))
  expect_gt(out$p_value, 0.05)
})

test_that("iv_testjfe multivalued rejects a large violation", {
  skip_on_cran()
  set.seed(2)
  K <- 15
  n <- 3000
  judge <- sample.int(K, n, replace = TRUE)
  d <- vapply(judge, function(j) {
    u <- runif(1)
    p_hi <- 0.1 + 0.03 * j
    p_md <- 0.4
    if (u < p_hi) 2L else if (u < p_hi + p_md) 1L else 0L
  }, integer(1))
  # Direct non-linear judge effect
  y <- rnorm(n, mean = d + 1.0 * sin(judge))
  out <- iv_testjfe(y, d, judge, n_boot = 30, parallel = FALSE)
  expect_lt(out$p_value, 0.05)
})

test_that("iv_testjfe accepts covariates and residualises internally", {
  set.seed(1)
  K <- 10
  n <- 1000
  judge <- sample.int(K, n, replace = TRUE)
  p_by_j <- 0.3 + 0.04 * seq_len(K)
  d <- rbinom(n, 1, p_by_j[judge])
  x <- rnorm(n)
  y <- rnorm(n, mean = d + 0.5 * x)
  out <- iv_testjfe(y, d, judge, x = x, n_boot = 50, parallel = FALSE)
  expect_s3_class(out, "iv_test")
  expect_equal(out$n_judges, K)
})

test_that("multivalued bootstrap with x perturbs the residualised indicators", {
  # A pure-noise covariate should leave the bootstrap distribution almost
  # unchanged. Previously the perturbation centred the raw indicators on
  # the judge means of the residualised indicators, which inflated every
  # bootstrap statistic (by about 46 percent here) and the critical value.
  set.seed(11)
  K <- 12
  j <- rep(seq_len(K), each = 150)
  n <- length(j)
  d <- rbinom(n, 2, plogis(-0.6 + 0.1 * j) * 0.9)
  y <- d + rnorm(n)
  x <- rnorm(n)
  set.seed(12)
  a <- iv_testjfe(y, d, j, method = "bootstrap", n_boot = 200,
                  parallel = FALSE)
  set.seed(12)
  b <- iv_testjfe(y, d, j, x = x, method = "bootstrap", n_boot = 200,
                  parallel = FALSE)
  expect_equal(mean(b$boot_stats), mean(a$boot_stats), tolerance = 0.05)
  expect_lt(abs(b$p_value_bootstrap - a$p_value_bootstrap), 0.05)
})

test_that("rows with zero weight do not enter the bootstrap", {
  # A zero-weight row drops out of every judge mean, so it must drop out
  # of the bootstrap too. The zero-weight rows sit at the end, so with the
  # same seed the kept rows draw the same multipliers as the subsample
  # run, and with n_boot = 1 the single bootstrap statistic, relative to
  # T_n, must match. Previously the perturbation ignored the weights and
  # divided by the judge's row count, so the zero-weight rows added noise.
  for (treat in c("binary", "multi")) {
    for (s in 1:3) {
      set.seed(20 + s)
      K <- 10
      j <- rep(seq_len(K), each = 120)
      n <- length(j)
      d <- if (treat == "binary") {
        rbinom(n, 1, 0.2 + 0.05 * j)
      } else {
        rbinom(n, 2, plogis(-0.6 + 0.1 * j) * 0.9)
      }
      y <- d + rnorm(n)
      n0 <- 300
      j0 <- sample(seq_len(K), n0, replace = TRUE)
      d0 <- if (treat == "binary") rbinom(n0, 1, 0.5) else rbinom(n0, 2, 0.4)
      y0 <- d0 + rnorm(n0, sd = 3)
      w <- c(rep(1, n), rep(0, n0))
      set.seed(100 + s)
      sub <- iv_testjfe(y, d, j, method = "bootstrap", n_boot = 1,
                        parallel = FALSE)
      set.seed(100 + s)
      full <- iv_testjfe(c(y, y0), c(d, d0), c(j, j0), weights = w,
                         method = "bootstrap", n_boot = 1, parallel = FALSE)
      expect_equal(full$boot_stats / full$statistic,
                   sub$boot_stats / sub$statistic, tolerance = 1e-8)
    }
  }
})

test_that("rows with zero weight drop out of the asymptotic test", {
  # Zero-weight rows must leave the statistic and p-value exactly as on
  # the subsample without them. Previously they still counted in the
  # degrees of freedom of the pooled variance, inflating the statistic.
  for (treat in c("binary", "multi")) {
    set.seed(41)
    K <- 10
    j <- rep(seq_len(K), each = 120)
    n <- length(j)
    d <- if (treat == "binary") {
      rbinom(n, 1, 0.2 + 0.05 * j)
    } else {
      rbinom(n, 2, plogis(-0.6 + 0.1 * j) * 0.9)
    }
    y <- d + rnorm(n)
    n0 <- 300
    j0 <- sample(seq_len(K), n0, replace = TRUE)
    d0 <- if (treat == "binary") rbinom(n0, 1, 0.5) else rbinom(n0, 2, 0.4)
    y0 <- d0 + rnorm(n0, sd = 3)
    sub <- iv_testjfe(y, d, j, n_boot = 0, parallel = FALSE)
    full <- iv_testjfe(c(y, y0), c(d, d0), c(j, j0),
                       weights = c(rep(1, n), rep(0, n0)),
                       n_boot = 0, parallel = FALSE)
    expect_equal(full$statistic, sub$statistic, tolerance = 1e-10)
    expect_equal(full$p_value, sub$p_value, tolerance = 1e-10)
  }
})

test_that("asymptotic iv_testjfe holds size under survey weights", {
  skip_on_cran()
  # Survey weights of 1 or 4 under a valid design. Weighting each judge by
  # its total weight instead of its Kish effective size inflated the
  # statistic by mean(w^2) / mean(w)^2 = 1.36 and the 5% test rejected
  # about 29% of the time.
  K <- 20
  j <- rep(seq_len(K), each = 150)
  n <- length(j)
  sims <- vapply(seq_len(300), function(r) {
    set.seed(5000 + r)
    d <- rbinom(n, 1, 0.2 + 0.03 * (j - 1))
    w <- 1 + 3 * rbinom(n, 1, 0.5)
    y <- d + rnorm(n)
    o <- iv_testjfe(y, d, j, weights = w, n_boot = 0, parallel = FALSE)
    c(o$statistic, o$p_value)
  }, numeric(2))
  expect_gt(mean(sims[1, ]) / (K - 2), 0.85)
  expect_lt(mean(sims[1, ]) / (K - 2), 1.15)
  expect_lt(mean(sims[2, ] < 0.05), 0.10)
})

test_that("bootstrap uses Gaussian multipliers only when the weights vary", {
  # With uneven weights a few large weights can dominate a judge's sum,
  # and Rademacher multipliers then give thinner tails than the normal
  # weighted mean (7.6% rejection at nominal 5% with lognormal weights).
  # One bootstrap draw consumes exactly one multiplier vector, so the
  # random-number state afterwards shows which family was used.
  set.seed(51)
  K <- 8
  j <- rep(seq_len(K), each = 60)
  n <- length(j)
  d <- rbinom(n, 1, 0.2 + 0.05 * j)
  y <- d + rnorm(n)
  w_ln <- exp(rnorm(n))
  next_unif <- function(weights) {
    force(weights)
    set.seed(7)
    iv_testjfe(y, d, j, weights = weights, method = "bootstrap",
               n_boot = 1, parallel = FALSE)
    runif(1)
  }
  set.seed(7); invisible(stats::rnorm(n)); after_gauss <- runif(1)
  set.seed(7); invisible(sample(c(-1, 1), n, replace = TRUE))
  after_rad <- runif(1)
  expect_equal(next_unif(w_ln), after_gauss)
  expect_equal(next_unif(NULL), after_rad)
  expect_equal(next_unif(rep(2.5, n)), after_rad)
  expect_equal(next_unif(rep(c(0, 3), length.out = n)), after_rad)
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
