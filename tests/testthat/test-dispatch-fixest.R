test_that("extract_iv_data.fixest returns y, d, z from a fitted feols IV model", {
  skip_if_not_installed("fixest")
  set.seed(1)
  n <- 400
  df <- data.frame(
    z = sample(0:1, n, replace = TRUE),
    x = rnorm(n)
  )
  df$d <- rbinom(n, 1, 0.3 + 0.4 * df$z)
  df$y <- rnorm(n, mean = df$d + 0.2 * df$x)
  m <- fixest::feols(y ~ x | d ~ z, data = df)
  yz <- ivcheck:::extract_iv_data(m)
  expect_equal(length(yz$y), n)
  expect_equal(length(yz$d), n)
  expect_equal(length(yz$z), n)
})

test_that("iv_kitagawa dispatches on a fitted fixest IV model", {
  skip_if_not_installed("fixest")
  set.seed(1)
  n <- 400
  df <- data.frame(z = sample(0:1, n, replace = TRUE))
  df$d <- rbinom(n, 1, 0.3 + 0.4 * df$z)
  df$y <- rnorm(n, mean = df$d)
  m <- fixest::feols(y ~ 1 | d ~ z, data = df)
  out <- iv_kitagawa(m, n_boot = 50, parallel = FALSE)
  expect_s3_class(out, "iv_test")
  expect_equal(out$n, n)
})

test_that("iv_check dispatches on a fitted fixest IV model and returns a tidy table", {
  skip_if_not_installed("fixest")
  set.seed(1)
  n <- 400
  df <- data.frame(z = sample(0:1, n, replace = TRUE))
  df$d <- rbinom(n, 1, 0.3 + 0.4 * df$z)
  df$y <- rnorm(n, mean = df$d)
  m <- fixest::feols(y ~ 1 | d ~ z, data = df)
  chk <- iv_check(m, n_boot = 30, parallel = FALSE)
  expect_s3_class(chk, "iv_check")
  expect_true(nrow(chk$table) >= 1L)
  expect_named(chk$table, c("test", "statistic", "p_value", "verdict"))
})

test_that("extract_iv_data.fixest errors on non-IV fixest models", {
  skip_if_not_installed("fixest")
  set.seed(1)
  n <- 200
  df <- data.frame(y = rnorm(n), x = rnorm(n))
  m <- fixest::feols(y ~ x, data = df)
  expect_error(ivcheck:::extract_iv_data(m), "not an IV model")
})

test_that("weights in a fitted model are used", {
  skip_if_not_installed("fixest")
  skip_if_not_installed("ivreg")
  df <- model_data()
  statistic <- function(...) iv_kitagawa(..., n_boot = 0)$statistic
  by_hand <- statistic(df$y, df$d, df$j, weights = df$w)
  expect_false(isTRUE(all.equal(by_hand, statistic(df$y, df$d, df$j))))
  expect_equal(statistic(fixest::feols(y ~ 1 | d ~ j, df, weights = ~w)), by_hand)
  expect_equal(statistic(ivreg::ivreg(y ~ d | j, data = df, weights = w)), by_hand)
})

test_that("a data frame changed after the fit stops the test", {
  skip_if_not_installed("fixest")
  df <- model_data()
  m <- fixest::feols(y ~ 1 | d ~ j, df)
  before <- iv_kitagawa(m, n_boot = 0)$statistic
  df$y <- rnorm(nrow(df))
  expect_equal(iv_kitagawa(m, n_boot = 0)$statistic, before)
  df$j <- rev(df$j)
  expect_error(iv_kitagawa(m, n_boot = 0), "Could not recover the data")
})

test_that("models with factor instruments, dummies and text are tested", {
  skip_if_not_installed("fixest")
  skip_if_not_installed("ivreg")
  df <- model_data()
  statistic <- function(...) iv_kitagawa(..., n_boot = 0)$statistic
  s <- statistic(df$y, df$d, df$j)
  expect_equal(statistic(df$y, df$d, model.matrix(~ 0 + jf, df)), s)
  expect_equal(statistic(df$y, df$d, paste("group", df$j)), s)
  f <- iv_kitagawa(fixest::feols(y ~ 1 | d ~ jf, df), n_boot = 0)
  expect_equal(f$statistic, s)
  expect_true(all(c(f$binding$z_low, f$binding$z_high) %in% levels(df$jf)))
  expect_equal(statistic(fixest::feols(y ~ 1 | d ~ i(j), df)), s)
  expect_equal(statistic(ivreg::ivreg(y ~ d | jf, data = df)), s)
  expect_equal(statistic(ivreg::ivreg(y ~ dl | z, data = df)), statistic(df$y, df$d, df$z))
  expect_equal(statistic(df$y, df$d, df$z == 1), statistic(df$y, df$d, df$z))
})

test_that("a model whose instrument is nested in a control keeps every group of both", {
  skip_if_not_installed("fixest")
  skip_if_not_installed("ivreg")
  # Their dummies are collinear. fixest drops the control from its first stage, and
  # ivreg drops whichever dummies come last.
  set.seed(11)
  village <- sample(12, 1500, TRUE)
  district <- (village - 1) %/% 4 + 1
  d <- rbinom(1500, 1, 0.1 + 0.06 * village)
  df <- data.frame(y = rnorm(1500, d + district), d, village = factor(village),
                   district = factor(district), vn = village, dn = district)
  models <- suppressWarnings(suppressMessages(list(
    fixest::feols(y ~ district | d ~ village, df),
    fixest::feols(y ~ factor(dn) | d ~ factor(vn), df),
    fixest::feols(y ~ i(dn) | d ~ i(vn), df),
    ivreg::ivreg(y ~ d + district | village + district, data = df),
    ivreg::ivreg(y ~ d + district | district + village, data = df),
    ivreg::ivreg(y ~ district | d | village, data = df)
  )))
  for (m in models) {
    got <- ivcheck:::extract_iv_data(m)
    expect_equal(got$y, df$y)
    expect_equal(as.numeric(got$d), as.numeric(d))
    expect_identical(as.integer(as.character(factor(got$z, labels = sort(unique(village))))), village)
    expect_equal(unname(got$x), unname(stats::model.matrix(~ district, df)[, -1]), ignore_attr = TRUE)
  }
})
