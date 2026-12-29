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
  m <- fixest::feols(y ~ 1 | court | d ~ z, df)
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

test_that("a rejection by the test for judges names the other explanation", {
  skip_if_not_installed("fixest")
  set.seed(1)
  df <- data.frame(judge = rep(1:60, each = 60))
  df$d <- rbinom(3600, 1, 0.2 + 0.01 * df$judge)
  df$y <- rnorm(3600, df$d + (df$judge == 7))
  r <- iv_check(fixest::feols(y ~ 1 | d ~ factor(judge), df), n_boot = 0)
  expect_identical(r$table$verdict, "reject")
  expect_match(r$overall, "effect differs between people")
  expect_match(paste(cli::cli_fmt(print(r$results$testjfe)), collapse = " "),
               "effect\\s+differs")
})
