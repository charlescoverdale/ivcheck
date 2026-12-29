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

# The test written out with full matrices. The slope is found by search: it is where
# the moments are smallest relative to their noise. Every case adds the square of its
# own part to the variance of the moments.
slow_reference <- function(y, d, judge, x = NULL) {
  z <- stats::model.matrix(~ 0 + factor(judge))
  k <- ncol(z)
  base <- cbind(rep(1, length(y)), x)
  net <- function(m) stats::lm.fit(base, m)$residuals
  zt <- net(z)
  g_y <- crossprod(zt, y)
  g_d <- crossprod(zt, d)
  e <- eigen(crossprod(zt), symmetric = TRUE)
  keep <- e$values > 1e-8 * e$values[1]
  a <- t(e$vectors[, keep]) / sqrt(e$values[keep])
  full <- cbind(z, x)
  hat <- full %*% pseudo_inverse(crossprod(full)) %*% t(full)
  # Expected sum of squared residuals of each judge, over the variance
  left <- (diag(length(y)) - hat)^2
  df_j <- rowsum(rowSums(left), judge)[, 1]
  n_j <- as.numeric(table(judge))
  inflate <- (n_j / df_j)[match(judge, sort(unique(judge)))]
  e_y <- drop(y - hat %*% y)
  e_d <- drop(d - hat %*% d)
  size <- rowSums(tcrossprod(zt, a)^2)
  noise <- function(b) sum((e_y - b * e_d)^2 * inflate * size)
  relative <- function(b) sum((a %*% (g_y - b * g_d))^2) / noise(b)
  b <- stats::optimize(relative, c(-20, 20), tol = 1e-12)$minimum
  g <- a %*% (g_y - b * g_d)
  first <- a %*% g_d - g * sum((e_y - b * e_d) * e_d * inflate * size) / noise(b)
  a <- a - tcrossprod(qr.Q(qr(first))) %*% a
  u <- e_y - b * e_d
  row <- u^2 * inflate
  part <- tcrossprod(zt, a) * sqrt(row)
  v <- crossprod(part)
  t_j <- rowsum(rowSums(part^2), judge)[, 1]
  nu <- n_j - 1
  q <- sum(g^2)
  df <- c(sum(diag(v))^2 / (sum(v^2) - sum(2 * t_j^2 / (nu + 2))),
          sum(diag(v))^2 / sum(t_j^2 / nu))
  df[1] <- min(df[1], sum(keep) - 1)
  list(slope = b, statistic = q * sum(df_j) / sum(u^2), df = df,
       p = stats::pf(q / sum(diag(v)), df[1], df[2], lower.tail = FALSE))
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
    slow <- slow_reference(y, d, judge, covariates)
    r <- iv_testjfe(y, d, judge, x = covariates, n_boot = 0)
    expect_equal(r$test_slope[["slope"]], slow$slope, tolerance = 1e-6)
    expect_equal(r$statistic, slow$statistic, tolerance = 1e-6)
    expect_equal(r$df, slow$df, tolerance = 1e-6)
    expect_equal(r$p_value, slow$p, tolerance = 1e-6)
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
    r <- iv_testjfe(y, d, judge, x = x, n_boot = 0)
    c(r$p_value, stats::pchisq(r$statistic, 19, lower.tail = FALSE))
  })
  expect_lt(mean(p[1, ] < 0.05), 0.10)
  expect_gt(mean(p[2, ] < 0.05), 0.30)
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
  expect_equal(r$statistic, (courts - judges) / (judges / (n - 20)), tolerance = 1e-8)
  # With equal variances the reference is close to chi-squared: 20 judges, 5
  # courts and 1 slope leave 14 degrees of freedom.
  expect_equal(r$p_value, stats::pchisq(r$statistic, 14, lower.tail = FALSE), tolerance = 0.05)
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
  own <- function(b) as.numeric(tapply(y - (b[1] + 2 * b[2] * p)[judge] * d, judge, stats::var))
  gap <- function(b) { r <- mu - basis %*% b; r - mean(r) }
  relative <- function(b) sum(200 * gap(b)^2) / ((1 - 1 / k) * sum(own(b)))
  start <- unname(stats::coef(stats::lm(mu ~ basis))[-1])
  b <- stats::optim(start, relative, control = list(reltol = 1e-14, maxit = 5000))$par
  b <- stats::optim(b, relative, control = list(reltol = 1e-15, maxit = 5000))$par

  r <- quiet_testjfe(y, d, judge, basis_order = 2, n_boot = 0)
  expect_equal(unname(r$coef[-1]), start, tolerance = 1e-8)
  expect_equal(unname(r$test_slope), b, tolerance = 1e-4)
  v <- own(b)
  stat <- sum(200 * gap(b)^2) / mean(v)
  expect_equal(r$statistic, stat, tolerance = 1e-6)
  # The curve, less what moves with the noise in the gaps, taken out of the judges' means
  with_d <- as.numeric(tapply(seq_along(y), judge, function(i) {
    stats::cov(y[i] - (b[1] + 2 * b[2] * p[judge[i[1]]]) * d[i], d[i])
  }))
  curve <- scale(basis, scale = FALSE) - gap(b) %*% colSums(with_d * cbind(1, 2 * p)) / sum(v)
  m <- diag(k) - 1 / k - curve %*% solve(crossprod(curve), t(curve))
  trace <- sum(diag(m %*% (v * t(m))))
  part <- colSums(m^2) * v
  df1 <- trace^2 / (sum((m %*% (v * t(m)))^2) - sum(2 * part^2 / 201))
  df2 <- trace^2 / sum(part^2 / 199)
  expect_equal(r$df, c(min(df1, k - 3), df2), tolerance = 1e-5)
  expect_equal(r$p_value, stats::pf(stat * mean(v) / trace, r$df[1], df2, lower.tail = FALSE),
               tolerance = 1e-5)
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
