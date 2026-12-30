# Fit plus residual is not exactly the variable. Up to 0.1.4's first draft the
# tests read the outcome and the treatment that way

test_that("a fixest model gives the same answer as the vectors, for any outcome", {
  skip_if_not_installed("fixest")
  set.seed(5)
  n <- 1000
  z <- rbinom(n, 1, 0.5)
  d <- as.integer(runif(n) < 0.3 + 0.4 * z)
  score <- sample(1:7, n, TRUE)
  outcomes <- list(
    change = sample(-3:3, n, TRUE),
    sign = sample(c(-1, 1), n, TRUE),
    standardised = (score - mean(score)) / sd(score)
  )
  for (y in outcomes) {
    df <- data.frame(y, d, z)
    m <- fixest::feols(y ~ 1 | d ~ z, df)
    data <- extract_iv_data(m)
    expect_identical(data$y, as.numeric(y))
    expect_identical(data$d, as.numeric(d))
    set.seed(1)
    fitted <- iv_kitagawa(m, n_boot = 50, parallel = FALSE)
    set.seed(1)
    raw <- iv_kitagawa(y, d, z, n_boot = 50, parallel = FALSE)
    expect_equal(fitted$statistic, raw$statistic)
    expect_equal(fitted$p_value, raw$p_value)
  }
})

test_that("a covariate that pushes the first stage below zero leaves the treatment binary", {
  skip_if_not_installed("fixest")
  set.seed(1)
  for (i in 1:10) {
    n <- 1000
    x <- rnorm(n)
    z <- rbinom(n, 1, plogis(x))
    d <- as.integer(runif(n) < plogis(-1.5 + 1.5 * z + x))
    df <- data.frame(y = x + rnorm(n), d, z, x)
    data <- extract_iv_data(fixest::feols(y ~ x | d ~ z, df))
    expect_identical(data$d, as.numeric(d))
  }
})

test_that("text has no order as a treatment", {
  set.seed(1)
  d <- sample(c("none", "part", "full"), 300, TRUE)
  z <- rbinom(300, 1, 0.5)
  expect_error(iv_kitagawa(rnorm(300), d, z, n_boot = 20), "text")
  expect_no_error(iv_kitagawa(rnorm(300), factor(d, c("none", "part", "full")), z, n_boot = 20))
  expect_no_error(iv_kitagawa(rnorm(300), ifelse(d == "none", "no", "yes"), z, n_boot = 20))
})

test_that("iv_power does not take a covariate it would cut loose", {
  z <- rbinom(200, 1, 0.5)
  d <- rbinom(200, 1, 0.3 + 0.4 * z)
  expect_error(iv_power(rnorm(200), d, z, method = "mw", n_sims = 2, x = rnorm(200)), "covariate")
})

test_that("a level that the draws cannot support gives a warning", {
  z <- rbinom(200, 1, 0.5)
  d <- rbinom(200, 1, 0.3 + 0.4 * z)
  expect_warning(r <- iv_kitagawa(rnorm(200), d, z, n_boot = 50, alpha = 0.001), "at least 999")
  expect_no_warning(iv_kitagawa(rnorm(200), d, z, n_boot = 19, alpha = 0.05))
  expect_match(paste(cli::cli_fmt(print(r)), collapse = " "), "at 0.001", fixed = TRUE)
  # iv_power() says it once, not for every simulated sample
  said <- capture_warnings(iv_power(rnorm(200), d, z, n_sims = 5, n_boot = 10, delta_grid = 0, parallel = FALSE))
  expect_length(said, 1L)
})
