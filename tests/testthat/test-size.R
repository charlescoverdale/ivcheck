# Monte Carlo size checks under a valid instrument, one per test.
#
# Each block simulates R datasets in which the instrument is valid and
# records how often the test rejects at alpha = 0.05. The bounds are set
# from the Monte Carlo standard error, sqrt(alpha * (1 - alpha) / R):
#
# * Kitagawa and Mourifie-Wan are conservative by construction (the
#   standard-error trimming and least-favourable critical values push size
#   below nominal), so the check is one-sided: the rejection rate must not
#   exceed alpha by more than 2.33 standard errors.
# * Frandsen-Lefgren-Leslie uses an asymptotic chi-squared reference, so
#   size should sit near nominal: the check is two-sided at 2.58 standard
#   errors, which also catches a test that never rejects.
#
# The "boundary" designs make the instrument irrelevant for treatment, so
# the testable inequalities hold with equality. That is the least
# favourable null for a test that takes the direction of the first stage
# as known. iv_kitagawa() and iv_mw() reject less often there, because both
# directions have to be rejected. The "interior" designs have a strong
# first stage.
#
# Larger grids, with uneven cells, covariates, weights and multivalued
# treatment, are in data-raw/size-study.

size_alpha <- 0.05
size_reps <- 200L
size_se <- sqrt(size_alpha * (1 - size_alpha) / size_reps)

rejection_rate <- function(sim, seed) {
  p <- vapply(seq_len(size_reps), function(s) {
    set.seed(seed + s)
    sim()
  }, numeric(1))
  mean(p < size_alpha)
}

test_that("iv_kitagawa does not over-reject at the least favourable null", {
  skip_on_cran()
  n <- 600
  rate <- rejection_rate(function() {
    z <- rbinom(n, 1, 0.5)
    d <- rbinom(n, 1, 0.5)          # instrument irrelevant for D
    y <- rnorm(n, mean = d)
    iv_kitagawa(y, d, z, n_boot = 99, parallel = FALSE)$p_value
  }, seed = 81000)
  expect_lte(rate, size_alpha + 2.33 * size_se)
})

test_that("iv_kitagawa does not over-reject with a strong first stage", {
  skip_on_cran()
  n <- 600
  rate <- rejection_rate(function() {
    z <- rbinom(n, 1, 0.5)
    d <- rbinom(n, 1, 0.3 + 0.4 * z)
    y <- rnorm(n, mean = d)
    iv_kitagawa(y, d, z, n_boot = 99, parallel = FALSE)$p_value
  }, seed = 82000)
  expect_lte(rate, size_alpha + 2.33 * size_se)
})

test_that("iv_kitagawa controls size for ordered multivalued D on the intensive margin", {
  # Valid instrument that moves half the sample from D = 1 to D = 2 and
  # leaves the rest at D = 0 (design from Martin Eckhoff Andresen). The
  # event D >= 1 keeps the movers but their outcome shifts, so the
  # interior cumulative-tail inequality tested up to 0.1.3 fails here and
  # that version rejected in every replication.
  skip_on_cran()
  n <- 600
  rate <- rejection_rate(function() {
    z <- rbinom(n, 1, 0.5)
    mover <- rbinom(n, 1, 0.5)
    d <- ifelse(mover == 1, 1 + z, 0)
    y <- mover * (d - 1) + rnorm(n)
    iv_kitagawa(y, d, z, n_boot = 99, parallel = FALSE)$p_value
  }, seed = 85000)
  expect_lte(rate, size_alpha + 2.33 * size_se)
})

test_that("iv_mw does not over-reject at the least favourable null with a covariate", {
  skip_on_cran()
  n <- 600
  rate <- rejection_rate(function() {
    x <- runif(n)
    z <- rbinom(n, 1, 0.5)
    d <- rbinom(n, 1, 0.3 + 0.4 * x)  # instrument irrelevant given x
    y <- rnorm(n, mean = d + x)
    # Coarser grids than the default, for speed.
    iv_mw(y, d, z, x = x, n_boot = 99, x_grid_size = 8, y_grid_size = 15,
          parallel = FALSE)$p_value
  }, seed = 83000)
  expect_lte(rate, size_alpha + 2.33 * size_se)
})

test_that("iv_mw does not over-reject with a strong first stage and a covariate", {
  skip_on_cran()
  n <- 600
  rate <- rejection_rate(function() {
    x <- runif(n)
    z <- rbinom(n, 1, 0.5)
    d <- rbinom(n, 1, 0.2 + 0.4 * z + 0.2 * x)
    y <- rnorm(n, mean = d + x)
    # Coarser grids than the default, for speed.
    iv_mw(y, d, z, x = x, n_boot = 99, x_grid_size = 8, y_grid_size = 15,
          parallel = FALSE)$p_value
  }, seed = 84000)
  expect_lte(rate, size_alpha + 2.33 * size_se)
})

test_that("iv_testjfe has size near nominal in a valid judge design", {
  skip_on_cran()
  n <- 1000
  K <- 10
  p_by_judge <- 0.2 + 0.05 * seq_len(K)
  rate <- rejection_rate(function() {
    judge <- sample.int(K, n, replace = TRUE)
    d <- rbinom(n, 1, p_by_judge[judge])
    y <- rnorm(n, mean = d)
    iv_testjfe(y, d, judge, n_boot = 10, parallel = FALSE)$p_value
  }, seed = 85000)
  expect_gte(rate, size_alpha - 2.58 * size_se)
  expect_lte(rate, size_alpha + 2.58 * size_se)
})
