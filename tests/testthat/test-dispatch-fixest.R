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

test_that("a model with judges in courts keeps every judge and every court", {
  skip_if_not_installed("fixest")
  skip_if_not_installed("ivreg")
  # Judge and court dummies are collinear. fixest drops the courts from its first
  # stage, and ivreg drops whichever dummies come last.
  set.seed(11)
  judge <- sample(12, 1500, TRUE)
  court <- (judge - 1) %/% 4 + 1
  d <- rbinom(1500, 1, 0.1 + 0.06 * judge)
  df <- data.frame(y = rnorm(1500, d + court), d, judge = factor(judge), court = factor(court), jn = judge, cn = court)
  by_hand <- iv_testjfe(df$y, d, judge, x = stats::model.matrix(~ court, df)[, -1], n_boot = 0)
  models <- suppressWarnings(suppressMessages(list(
    fixest::feols(y ~ court | d ~ judge, df),
    fixest::feols(y ~ factor(cn) | d ~ factor(jn), df),
    fixest::feols(y ~ i(cn) | d ~ i(jn), df),
    ivreg::ivreg(y ~ d + court | judge + court, data = df),
    ivreg::ivreg(y ~ d + court | court + judge, data = df),
    ivreg::ivreg(y ~ court | d | judge, data = df)
  )))
  for (m in models) {
    r <- iv_testjfe(m, n_boot = 0)
    expect_equal(r$p_value, by_hand$p_value)
    expect_equal(r$n_judges, 12L)
    expect_equal(as.character(r$binding$judge), as.character(by_hand$binding$judge))
    # Kitagawa's test takes no controls, so iv_check() leaves it out
    expect_no_match(paste(suppressWarnings(iv_check(m, n_boot = 5, parallel = FALSE))$table$test, collapse = " "), "Kitagawa")
  }
})
