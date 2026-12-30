test_that("iv_check rejects unknown test names", {
  expect_error(iv_check(NULL, tests = "banana"), "Unknown test name")
})

test_that("verdict_label returns expected strings", {
  expect_identical(ivcheck:::verdict_label(0.01, 0.05), "reject")
  expect_identical(ivcheck:::verdict_label(0.50, 0.05), "pass")
  expect_true(is.na(ivcheck:::verdict_label(NA_real_, 0.05)))
})

test_that("overall_verdict handles all-NA and mixed p-values", {
  expect_match(
    ivcheck:::overall_verdict(c(NA_real_, NA_real_), 0.05),
    "inconclusive"
  )
  expect_match(
    ivcheck:::overall_verdict(c(0.01, 0.5), 0.05),
    "reject"
  )
  expect_match(
    ivcheck:::overall_verdict(c(0.3, 0.5), 0.05),
    "cannot reject"
  )
})

test_that("iv_check gives the real reason a model cannot be tested", {
  skip_if_not_installed("fixest")
  df <- model_data()
  m <- fixest::feols(y ~ 1 | district | d ~ z, df)
  msg <- tryCatch(iv_check(m), error = function(e) {
    paste(conditionMessage(e), conditionMessage(e$parent))
  })
  expect_match(msg, "fixed effects")
  expect_no_match(msg, "not appear to be an IV model")
})

test_that("iv_check does not run Kitagawa's test twice", {
  skip_if_not_installed("fixest")
  df <- model_data()
  m <- fixest::feols(y ~ 1 | d ~ z, df)
  set.seed(1)
  a <- iv_check(m, n_boot = 50, parallel = FALSE)
  expect_identical(a$table$test, "Kitagawa (2015)")
  set.seed(1)
  expect_message(b <- iv_check(m, tests = c("kitagawa", "mw"), n_boot = 50, parallel = FALSE),
                 "Kitagawa's test")
  expect_identical(a$table, b$table)
})

test_that("iv_check says what it does with an instrument that has many values", {
  skip_if_not_installed("fixest")
  set.seed(1)
  df <- data.frame(g = rep(1:60, each = 20))
  df$d <- rbinom(1200, 1, 0.2 + 0.01 * df$g)
  df$y <- rnorm(1200, df$d)
  df$continuous <- df$d + rnorm(1200)
  df$x <- rnorm(1200)
  df$ten <- df$g %% 10
  df$twenty <- df$g %% 20
  fit <- function(z, x = "1") {
    fixest::feols(stats::as.formula(paste("y ~", x, "| d ~", z)), df)
  }
  check <- function(m) suppressWarnings(iv_check(m, n_boot = 19, parallel = FALSE))
  # Above 50 values neither test runs, with or without covariates
  expect_error(check(fit("factor(g)")), "60 values")
  expect_error(check(fit("continuous")), "four or five bands")
  expect_error(check(fit("factor(g)", "x")), "60 values")
  # From 20 on it runs, with a message
  expect_message(a <- check(fit("factor(twenty)")), "20 values")
  expect_identical(a$table$test, "Kitagawa (2015)")
  expect_no_message(b <- check(fit("factor(ten)")))
  expect_identical(b$table$test, "Kitagawa (2015)")
})
