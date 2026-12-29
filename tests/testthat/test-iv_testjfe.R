test_that("iv_testjfe returns an iv_test object with the right structure", {
  set.seed(1)
  n <- 500
  judge <- sample.int(10, n, replace = TRUE)
  d <- rbinom(n, 1, 0.3 + 0.02 * judge)
  y <- rnorm(n, mean = d)
  out <- quiet_testjfe(y, d, judge, n_boot = 50, parallel = FALSE)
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
  r1 <- quiet_testjfe(y, d, judge, n_boot = 30, parallel = FALSE,
                   basis_order = 1L)
  r2 <- quiet_testjfe(y, d, judge, n_boot = 30, parallel = FALSE,
                   basis_order = 2L)
  r3 <- quiet_testjfe(y, d, judge, n_boot = 30, parallel = FALSE,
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

test_that("iv_testjfe null distribution is approximately chi-squared", {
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
  # The least of a chi-squared(19) over slopes: mean ~ 18 and sd ~ 6. Allow generous slack.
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
  out <- quiet_testjfe(y, d, judge, n_boot = 30, parallel = FALSE)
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
  draw <- function(middle) {
    vapply(judge, function(j) {
      u <- runif(1)
      p_hi <- 0.1 + 0.03 * j
      if (u < p_hi) 2L else if (u < p_hi + middle[j]) 1L else 0L
    }, integer(1))
  }
  # Direct non-linear judge effect
  d <- draw(0.2 + 0.25 * (seq_len(K) %% 3 == 0))
  y <- rnorm(n, mean = d + 1.0 * sin(judge))
  out <- iv_testjfe(y, d, judge, n_boot = 30, parallel = FALSE)
  expect_lt(out$p_value, 0.05)
  # If one level is as common for every judge, nothing pins down its effect
  d <- draw(rep(0.4, K))
  expect_warning(iv_testjfe(rnorm(n, d), d, judge, n_boot = 0), "first-stage F of")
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
  a <- quiet_testjfe(y, d, j, method = "bootstrap", n_boot = 200,
                  parallel = FALSE)
  set.seed(12)
  b <- quiet_testjfe(y, d, j, x = x, method = "bootstrap", n_boot = 200,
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
      sub <- quiet_testjfe(y, d, j, method = "bootstrap", n_boot = 1,
                        parallel = FALSE)
      set.seed(100 + s)
      full <- quiet_testjfe(c(y, y0), c(d, d0), c(j, j0), weights = w,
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
    sub <- quiet_testjfe(y, d, j, n_boot = 0, parallel = FALSE)
    full <- quiet_testjfe(c(y, y0), c(d, d0), c(j, j0),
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
    quiet_testjfe(y, d, j, weights = weights, method = "bootstrap",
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

# The test at a given slope, written out with full matrices. Every case adds the square
# of its own part to the variance of the moments.
slow_reference <- function(y, d, judge, x = NULL) {
  z <- stats::model.matrix(~ 0 + factor(judge))
  base <- cbind(rep(1, length(y)), x)
  zt <- stats::lm.fit(base, z)$residuals
  e <- eigen(crossprod(zt), symmetric = TRUE)
  keep <- e$values > 1e-8 * e$values[1]
  a <- t(e$vectors[, keep]) / sqrt(e$values[keep])
  full <- cbind(z, x)
  hat <- full %*% pseudo_inverse(crossprod(full)) %*% t(full)
  # Expected sum of squared residuals of each judge, over the variance
  df_j <- rowsum(rowSums((diag(length(y)) - hat)^2), judge)[, 1]
  n_j <- as.numeric(table(judge))
  inflate <- (n_j / df_j)[match(judge, sort(unique(judge)))]
  function(b) {
    u <- drop((diag(length(y)) - hat) %*% (y - b * d))
    q <- sum((a %*% crossprod(zt, y - b * d))^2)
    part <- tcrossprod(zt, a) * u * sqrt(inflate)
    v <- crossprod(part)
    slow_larger(slow_p(q, v, rowsum(rowSums(part^2), judge)[, 1], n_j),
                slow_pool(q, sum(u^2), nrow(a), length(y) - qr(full)$rank))
  }
}
# The same with one variance for all cases, and the larger of the two
slow_pool <- function(q, squares, rank, df) {
  q <- q * df / squares
  list(statistic = q, df = c(rank, df), p = stats::pf(q / rank, rank, df, lower.tail = FALSE))
}
slow_larger <- function(own, pooled) if (pooled$p > own$p) pooled else own
slow_p <- function(q, v, t_j, n_j) {
  trace <- sum(diag(v))
  df <- c(trace^2 / (sum(v^2) - sum(2 * t_j^2 / (n_j + 1))), trace^2 / sum(t_j^2 / (n_j - 1)))
  df[1] <- min(df[1], qr(v)$rank)
  list(statistic = q / trace * df[1], df = df, p = stats::pf(q / trace, df[1], df[2], lower.tail = FALSE))
}
pseudo_inverse <- function(m) {
  s <- svd(m)
  k <- s$d > 1e-10 * s$d[1]
  s$v[, k] %*% (t(s$u[, k]) / s$d[k])
}

test_that("iv_testjfe judges its statistic against each judge's own variance", {
  set.seed(21)
  court <- rep(1:3, c(300, 300, 200))
  judge <- c(sample(1:3, 300, TRUE), sample(4:6, 300, TRUE), sample(7:12, 200, TRUE))
  d <- rbinom(800, 1, 0.2 + 0.05 * judge)
  y <- rbinom(800, 1, c(0.05, 0.1, 0.45)[court] + 0.1 * d)
  x <- cbind(stats::model.matrix(~ factor(court))[, -1], age = rnorm(800) + 0.2 * judge)
  for (covariates in list(NULL, x[, 1:2], x)) {
    at <- slow_reference(y, d, judge, covariates)
    r <- quiet_testjfe(y, d, judge, x = covariates, n_boot = 0)
    slow <- at(r$test_slope[["slope"]])
    expect_equal(r$statistic, slow$statistic, tolerance = 1e-8)
    expect_equal(r$df, slow$df, tolerance = 1e-8)
    expect_equal(r$p_value, slow$p, tolerance = 1e-8)
    # The statistic and its degrees of freedom give back the p-value
    expect_equal(r$p_value, stats::pf(r$statistic / r$df[1], r$df[1], r$df[2], lower.tail = FALSE))
    # No other slope has a larger one
    others <- vapply(tan(seq(-1.57, 1.57, length.out = 60)), function(b) at(b)$p, 0)
    expect_true(all(others <= r$p_value + 1e-12))
  }
})

test_that("iv_testjfe keeps its level when judges are weak and people select into treatment", {
  skip_on_cran()
  # Propensities of 0.4 to 0.6, and the untreated differ from the treated. At the
  # slope of two-stage least squares the test rejected one valid design in four.
  judge <- rep(1:100, each = 50)
  p <- seq(0.4, 0.6, length.out = 100)[judge]
  set.seed(1)
  r <- replicate(200, {
    v <- rnorm(5000)
    d <- as.numeric(pnorm(v) < p)
    y <- 0.5 * d - 0.8 * v + 0.6 * rnorm(5000)
    suppressWarnings(iv_testjfe(y, d, judge, n_boot = 0))$p_value
  })
  expect_lt(mean(r < 0.05), 0.10)
  expect_gt(mean(r < 0.5), 0.35)
})

test_that("a few judges with much more variable outcomes do not make a valid instrument fail", {
  skip_on_cran()
  # 20 ordinary judges and a court of two with ten times the spread, all treating 40 to
  # 60 percent. At the slope of maximum likelihood the test rejected 11 percent.
  judge <- rep(1:22, each = 100)
  p <- c(seq(0.4, 0.6, length.out = 20), 0.4, 0.6)[judge]
  wild <- as.numeric(judge > 20)
  set.seed(6)
  r <- replicate(300, {
    v <- rnorm(2200)
    d <- as.numeric(pnorm(v) < p)
    y <- wild + 0.5 * d + (1 + 9 * wild) * (0.6 * rnorm(2200) - 0.8 * v)
    quiet_testjfe(y, d, judge, x = wild, n_boot = 0)$p_value
  })
  expect_lt(mean(r < 0.05), 0.07)
})

test_that("the result does not depend on units or on how the treatment is coded", {
  set.seed(8)
  judge <- rep(1:12, each = 80)
  d <- rbinom(960, 1, 0.15 + 0.05 * judge)
  y <- rnorm(960, d + 0.3 * (judge == 4), 1 + (judge > 8))
  x <- cbind(judge %% 2, rnorm(960))
  for (order in 1:2) for (covariates in list(NULL, x)) {
    p <- function(y, d) quiet_testjfe(y, d, judge, x = covariates, basis_order = order, n_boot = 0)$p_value
    expect_equal(c(p(1e-85 * y, d), p(1e80 * y, d), p(5 - 3 * y, d), p(y + 2 * d, d), p(y, 1 - d)),
                 rep(p(y, d), 5), tolerance = 1e-6)
  }
})

test_that("with three treatment values no slopes give a larger p-value", {
  set.seed(9)
  judge <- rep(1:10, each = 60)
  u <- runif(600)
  d <- (u < 0.3 + 0.05 * judge) + (u < 0.1 + 0.03 * (judge %% 5))
  y <- rnorm(600, d + 0.3 * (judge == 2), 1 + (judge > 7))
  r <- quiet_testjfe(y, d, judge, n_boot = 0)
  n_j <- rep(60, 10)
  at <- function(b) {
    u <- y - b[1] * (d == 1) - b[2] * (d == 2)
    m <- diag(10) - 1 / 10
    own <- as.numeric(tapply(u, judge, stats::var))
    q <- sum(60 * (tapply(u, judge, mean) - mean(u))^2)
    slow_larger(slow_p(q, m %*% (own * m), colSums(m^2) * own, n_j), slow_pool(q, sum(59 * own), 9, 590))$p
  }
  expect_equal(r$p_value, at(r$test_slope), tolerance = 1e-6)
  best <- max(vapply(1:20, function(i) stats::optim(rnorm(2, sd = 3), function(b) -at(b))$value * -1, 0))
  expect_gte(r$p_value, best - 1e-6)
})

test_that("a treatment that `x` explains, or that never differs, stops the test", {
  set.seed(10)
  judge <- rep(1:10, each = 40)
  d <- rbinom(400, 1, 0.05 * judge)
  expect_error(iv_testjfe(rnorm(400), d, judge, x = cbind(d, rnorm(400)), n_boot = 0), "do not identify")
  expect_error(iv_testjfe(rnorm(400), rep(0:1, 200), judge, n_boot = 0), "do not identify")
})

test_that("iv_testjfe says when judges are too weak or too small to test", {
  set.seed(2)
  judge <- rep(1:20, each = 50)
  d <- rbinom(1000, 1, 0.5)
  expect_warning(r <- iv_testjfe(rnorm(1000, d), d, judge, n_boot = 0), "first-stage F of")
  expect_lt(r$first_stage, 3)
  # With equal numbers of cases and one variance it is close to the usual F
  d <- rbinom(1000, 1, seq(0.1, 0.9, length.out = 20)[judge])
  expect_no_warning(r <- iv_testjfe(rnorm(1000, d), d, judge, n_boot = 0))
  usual <- stats::anova(stats::lm(d ~ factor(judge)))[["F value"]][1]
  expect_equal(r$first_stage, usual, tolerance = 1e-8)
  # Three judges need a larger F than twenty
  three <- rep(1:3, each = 200)
  d3 <- rep(0, 600)
  d3[c(1:80, 201:300, 401:520)] <- 1
  expect_warning(r <- iv_testjfe(rnorm(600, d3), d3, three, n_boot = 0), "differ too little")
  expect_gt(r$first_stage, 3)
  # Cases with next to no weight do not count
  w <- ifelse(judge == 5 & rep(1:50, 20) > 4, 1e-4, 1)
  expect_warning(iv_testjfe(rnorm(1000, d), d, judge, weights = w, n_boot = 0),
                 "1 of 20 judges has fewer than ten cases")
  few <- 1:903
  expect_warning(iv_testjfe(rnorm(1000, d)[few], d[few], judge[few], n_boot = 0),
                 "1 of 19 judges has fewer than ten cases")
})

test_that("iv_testjfe allows for courts with different base rates", {
  skip_on_cran()
  # Big courts where the outcome is rare, small ones where it is common. With
  # one variance for everybody the test rejected about half the time.
  court <- c(rep(1:3, each = 3), rep(4:5, each = 8))
  judge <- rep(1:25, c(rep(400, 9), rep(75, 16)))
  lenient <- 0.3 + stats::ave(1:25, court, FUN = function(i) seq(0, 0.4, length.out = length(i)))
  x <- stats::model.matrix(~ factor(court[judge]))[, -1]
  set.seed(1)
  p <- replicate(200, {
    d <- rbinom(length(judge), 1, lenient[judge])
    y <- rbinom(length(judge), 1, c(0.06, 0.4)[1 + (court[judge] > 3)] + 0.05 * d)
    r <- quiet_testjfe(y, d, judge, x = x, n_boot = 0)
    c(r$p_value, r$df[1])
  })
  expect_lt(mean(p[1, ] < 0.05), 0.10)
  # 25 judges in 5 courts leave 20 comparisons, of which a few carry most of the noise
  expect_lt(max(p[2, ]), 19)
})

test_that("iv_testjfe with few cases per judge does not reject too often", {
  skip_on_cran()
  set.seed(2)
  judge <- rep(1:100, each = 3)
  p <- replicate(300, {
    d <- rbinom(300, 1, seq(0.2, 0.8, length.out = 100)[judge])
    suppressWarnings(iv_testjfe(rnorm(300, d), d, judge, n_boot = 0))$p_value
  })
  expect_lt(mean(p < 0.05), 0.08)
})

test_that("a judge with one case gets the pooled variance", {
  set.seed(3)
  judge <- c(rep(1:10, each = 30), 11)
  d <- rbinom(301, 1, 0.2 + 0.05 * judge)
  y <- rnorm(301, d)
  r <- quiet_testjfe(y, d, judge, n_boot = 0)
  expect_true(is.finite(r$p_value) && all(is.finite(r$df)))
  r2 <- quiet_testjfe(y, d, judge, x = rnorm(301), basis_order = 2, n_boot = 0)
  expect_true(is.finite(r2$p_value) && all(is.finite(r2$df)))
})

test_that("iv_testjfe with court dummies has the Sargan statistic at its slope", {
  set.seed(3)
  n <- 6000
  court <- sample.int(5, n, TRUE)
  judge <- (court - 1) * 4 + sample.int(4, n, TRUE)
  d <- rbinom(n, 1, plogis(-1 + 0.8 * (judge %% 4)))
  y <- rnorm(n, d + 0.3 * court)
  x <- stats::model.matrix(~ factor(court))[, -1]
  r <- iv_testjfe(y, d, judge, x = x, n_boot = 0)

  # What the judges explain of the residual beyond the courts, over the variance within judges
  u <- y - r$test_slope[["slope"]] * d
  courts <- stats::deviance(stats::lm(u ~ factor(court)))
  judges <- stats::deviance(stats::lm(u ~ factor(judge)))
  expect_equal(r$statistic, (courts - judges) / (judges / (n - 20)), tolerance = 0.05)
  # With equal variances the reference is close to chi-squared: 20 judges in 5
  # courts leave 15 degrees of freedom.
  expect_equal(r$p_value, stats::pchisq(r$statistic, 15, lower.tail = FALSE), tolerance = 0.05)
  # `coef` is two-stage least squares. These judges differ clearly, so both slopes are close
  first <- stats::fitted(stats::lm(d ~ factor(judge)))
  tsls <- stats::coef(stats::lm(y ~ first + factor(court)))[["first"]]
  expect_equal(r$coef[["slope"]], tsls, tolerance = 1e-8)
  expect_equal(r$test_slope[["slope"]], tsls, tolerance = 0.01)
})

test_that("iv_testjfe names the odd judge also when the violation is large", {
  set.seed(4)
  judge <- rep(1:20, each = 150)
  d <- rbinom(3000, 1, seq(0.2, 0.7, length.out = 20)[judge])
  y <- rnorm(3000, d - 3 * (judge == 7))
  r <- iv_testjfe(y, d, judge, n_boot = 0)
  expect_equal(r$binding$judge, 7)
  expect_true(7 %in% c(r$worst_pair$judge_j, r$worst_pair$judge_k))
  expect_equal(unname(r$coef), unname(stats::coef(stats::lm(tapply(y, judge, mean) ~ tapply(d, judge, mean)))))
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
  basis <- cbind(p, p^2)
  # At slopes b, the noise in a judge's mean is that of y - (b1 + 2 b2 p) d
  at <- function(b) {
    own <- as.numeric(tapply(y - (b[1] + 2 * b[2] * p)[judge] * d, judge, stats::var))
    gap <- mu - basis %*% b
    m <- diag(k) - 1 / k
    q <- sum(200 * (gap - mean(gap))^2)
    slow_larger(slow_p(q, m %*% (own * m), colSums(m^2) * own, rep(200, k)),
                slow_pool(q, sum(199 * own), k - 1, 199 * k))
  }
  r <- quiet_testjfe(y, d, judge, basis_order = 2, n_boot = 0)
  expect_equal(unname(r$coef[-1]), unname(stats::coef(stats::lm(mu ~ basis))[-1]), tolerance = 1e-8)
  slow <- at(r$test_slope)
  expect_equal(r$statistic, slow$statistic, tolerance = 1e-6)
  expect_equal(r$df, slow$df, tolerance = 1e-6)
  expect_equal(r$p_value, slow$p, tolerance = 1e-6)
  best <- vapply(1:10, function(i) stats::optim(rnorm(2, sd = 5), function(b) -at(b)$p)$value, 0)
  expect_gte(r$p_value, max(-best) - 1e-6)
})

test_that("basis_order = 2 with covariates adds up what each case contributes", {
  set.seed(5)
  n <- 240
  judge <- rep(1:8, each = 30)
  x <- cbind(judge %% 2, rnorm(n) + 0.2 * judge)
  d <- rbinom(n, 1, 0.1 + 0.1 * judge)
  y <- rnorm(n, d + x[, 2], 1 + (judge > 5))
  r <- quiet_testjfe(y, d, judge, x = x, basis_order = 2, n_boot = 0)
  b <- r$test_slope

  z <- stats::model.matrix(~ 0 + factor(judge))
  zt <- stats::lm.fit(cbind(1, x), z)$residuals
  e <- eigen(crossprod(zt), symmetric = TRUE)
  a <- t(e$vectors[, 1:6]) / sqrt(e$values[1:6])
  centred <- scale(x, scale = FALSE)
  share <- function(d) stats::lm.fit(cbind(z, centred), d)$coefficients[1:8]
  moments <- function(y, d) { p <- share(d)[judge]; drop(a %*% crossprod(zt, y - b[1] * p - b[2] * p^2)) }
  full <- stats::lm(cbind(y, d) ~ 0 + z + centred)
  # What the noise of one case does to the moments, by a small step in its direction
  step <- 1e-4
  part <- t(vapply(seq_len(n), function(i) {
    move <- function(h) {
      y[i] <- y[i] + h * full$residuals[i, 1]
      d[i] <- d[i] + h * full$residuals[i, 2]
      moments(y, d)
    }
    (move(step) - move(-step)) / (2 * step)
  }, numeric(6)))
  used <- cbind(z, centred)
  hat <- used %*% pseudo_inverse(crossprod(used)) %*% t(used)
  df_j <- rowsum(rowSums((diag(n) - hat)^2), judge)[, 1]
  part <- part * sqrt(30 / df_j)[judge]
  own <- full$residuals[, 1] - (b[1] + 2 * b[2] * share(d)[judge]) * full$residuals[, 2]
  slow <- slow_larger(slow_p(sum(moments(y, d)^2), crossprod(part), rowsum(rowSums(part^2), judge)[, 1], rep(30, 8)),
                      slow_pool(sum(moments(y, d)^2), sum(own^2), 6, n - full$rank))
  expect_equal(r$statistic, slow$statistic, tolerance = 1e-5)
  expect_equal(r$df, slow$df, tolerance = 1e-5)
  expect_equal(r$p_value, slow$p, tolerance = 1e-5)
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
  expect_lt(off$p_value_bootstrap, 1e-10)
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

test_that("small judges in which a rare outcome never happens are no evidence", {
  # Their variance came out as zero, so their means looked exact (p = 0)
  j <- rep(1:5, c(5000, 20, 20, 20, 20))
  y <- numeric(length(j))
  y[seq(1, 5000, by = 50)] <- 1                       # 2 percent, none in the small ones
  d <- as.numeric(seq_along(j) %% 10 < c(5, 1, 3, 7, 9)[j])
  p <- function(y, ...) suppressWarnings(iv_testjfe(y, d, j, n_boot = 200, parallel = FALSE, ...))
  a <- p(y)
  expect_gt(a$p_value, 0.5)
  expect_gt(a$p_value_bootstrap, 0.5)
  # The same whatever the effect of the treatment, and with a covariate
  expect_equal(p(y + 3 * d)$p_value, a$p_value, tolerance = 1e-6)
  expect_gt(p(y, x = cos(seq_along(j)))$p_value, 0.5)
  # Judges whose cases all have the outcome are evidence
  expect_lt(p(replace(y, j == 3, 1))$p_value, 1e-3)
})

test_that("the p-value is the larger of two, with own variances and with one variance", {
  # A little noise on top of the rare outcome changes nothing
  j <- rep(1:5, c(5000, 20, 20, 20, 20))
  set.seed(4)
  y <- rnorm(length(j), sd = 0.01)
  y[seq(1, 5000, by = 50)] <- 1
  d <- as.numeric(seq_along(j) %% 10 < c(5, 1, 3, 7, 9)[j])
  expect_warning(r <- suppressWarnings(iv_testjfe(y, d, j, n_boot = 100, parallel = FALSE), classes = c("ivcheck_few_cases", "ivcheck_weak_judges")), "varies less for some judges")
  expect_lt(r$p_values[["judge"]], 0.05)
  expect_identical(r$p_values[["pooled"]], r$p_value)
  expect_gt(r$p_value, 0.5)
  expect_gte(r$p_value_bootstrap, r$p_value - 1e-12)
  # With one variance and no covariates the largest p-value is at the smallest root of
  # the Anderson-Rubin statistic
  size <- as.numeric(table(j))
  m <- rowsum(cbind(y, d), j) / size
  between <- crossprod(sqrt(size) * sweep(m, 2, colSums(m * size) / sum(size)))
  within <- crossprod(cbind(y, d) - m[j, ]) / (length(j) - 5)
  root <- min(Re(eigen(solve(within, between))$values))
  expect_equal(r$p_value, pf(root / 4, 4, length(j) - 5, lower.tail = FALSE), tolerance = 1e-8)
  expect_equal(r$statistic, root, tolerance = 1e-8)
  expect_equal(r$df, c(4, length(j) - 5))
})

test_that("the slope that fits is found when judges differ very clearly", {
  # Judges who treat nobody or everybody leave a window of slopes that is
  # thousands of times narrower than one degree. Compared with a fine grid.
  size <- c(rep(2e4, 6), 12)
  j <- rep(1:7, size)
  worst <- 0
  for (s in 1:6) {
    set.seed(s)
    d <- rbinom(length(j), 1, c(0, 0, 0, 1, 1, 1, 0.5)[j])
    y <- rnorm(length(j)) + 0.3 * d
    r <- suppressWarnings(iv_testjfe(y, d, j, n_boot = 0))
    a <- rowsum(cbind(y, d, y^2, d^2, y * d), j) / size
    nu <- size - 1
    m <- diag(7) - sqrt(outer(size, size)) / sum(size)
    at <- function(b) {
      v <- (a[, 3] - 2 * b * a[, 5] + b^2 * a[, 4] - (a[, 1] - b * a[, 2])^2) * size / nu
      part <- diag(m) * v
      square <- max(sum((m %*% (v * m))^2) - sum(2 * part^2 / (nu + 2)), sum(part)^2 / 6)
      q <- sum((m %*% (sqrt(size) * (a[, 1] - b * a[, 2])))^2)
      pf(q / sum(part), sum(part)^2 / square, sum(part)^2 / sum(part^2 / nu), lower.tail = FALSE)
    }
    grid <- max(vapply(0.3 + seq(-0.05, 0.05, length.out = 801), at, 0))
    worst <- max(worst, grid - r$p_value)
  }
  expect_lt(worst, 1e-6)
})

test_that("a huge effect, a high level or integer weights do not change the answer", {
  set.seed(3)
  j <- sample(6, 900, replace = TRUE)
  d <- rbinom(900, 1, 0.1 + 0.12 * j)
  x <- rnorm(900)
  y <- d + x + rnorm(900) + 0.4 * (j == 2)
  p <- function(y, ...) suppressWarnings(iv_testjfe(y, d, j, n_boot = 0, ...))
  a <- p(y)
  far <- p(y + 1e7 * d)
  expect_equal(far$p_value, a$p_value, tolerance = 1e-5)
  expect_equal(far$test_slope[["slope"]] - 1e7, a$test_slope[["slope"]], tolerance = 1e-5)
  high <- p(y + 1e9)
  expect_equal(high$p_value, a$p_value, tolerance = 1e-5)
  expect_equal(high$coef[["intercept"]] - 1e9, a$coef[["intercept"]], tolerance = 1e-5)
  expect_equal(high$binding$mu - 1e9, a$binding$mu, tolerance = 1e-5)
  expect_equal(p(y, x = x + 1e9)$p_value, p(y, x = x)$p_value, tolerance = 1e-5)
  expect_equal(p(y, weights = 1000000L * j)$p_value, p(y, weights = j)$p_value)
})
