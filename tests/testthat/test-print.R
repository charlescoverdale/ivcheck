test_that("print.iv_test runs without error on stub object", {
  set.seed(1)
  n <- 100
  z <- sample(0:1, n, replace = TRUE)
  d <- rbinom(n, 1, 0.5)
  y <- rnorm(n)
  out <- iv_kitagawa(y, d, z, n_boot = 10)
  expect_no_error(print(out))
  expect_invisible(print(out))
})

test_that("format.iv_test returns a character string", {
  set.seed(1)
  n <- 100
  z <- sample(0:1, n, replace = TRUE)
  d <- rbinom(n, 1, 0.5)
  y <- rnorm(n)
  out <- iv_kitagawa(y, d, z, n_boot = 10)
  expect_type(format(out), "character")
  expect_length(format(out), 1L)
})

test_that("a bootstrap p-value of zero prints as a bound, not as zero", {
  expect_equal(ivcheck:::format_p(0, 3L, n_boot = 1000), "< 0.001")
  expect_equal(ivcheck:::format_p(0, 3L, n_boot = 200), "< 0.005")
  expect_equal(ivcheck:::format_p(0.0342, 3L, n_boot = 1000), "0.0342")
  expect_equal(ivcheck:::p_clause(0, 3L, n_boot = 500), "p < 0.002")
  expect_equal(ivcheck:::p_clause(0.25, 3L, n_boot = 500), "p = 0.25")
  # Asymptotic p-values that underflow are bounded by machine precision
  expect_match(ivcheck:::format_p(0, 3L, n_boot = 1000, method = "asymptotic"),
               "^< 2\\.22e-16$")
  expect_equal(ivcheck:::format_p(NA_real_), "NA")

  out <- structure(list(test = "Kitagawa (2015)", statistic = 5.25,
                        p_value = 0, n_boot = 1000, alpha = 0.05, n = 10),
                   class = "iv_test")
  expect_equal(format(out), "Kitagawa (2015): stat = 5.250, p < 0.001")
})

test_that("summary() names and rounds where the largest violation lies", {
  binding <- list(z_low = 0, z_high = 100000, d = 0L, x = 28, x_lower = 24,
                  x_upper = 34.5678, y = Inf, y_lower = 6.21079177777873, y_upper = Inf)
  expect_equal(
    ivcheck:::format_binding(binding),
    paste("z_low: 0, z_high: 100000, d: 0, x: 28, x_lower: 24, x_upper: 34.6,",
          "y: Inf, y_lower: 6.21, y_upper: Inf")
  )
  expect_equal(
    ivcheck:::format_binding(list(z_low = "a", z_high = "b", direction = "D <= 1",
                                  y_lower = NA_real_, y_upper = NA_real_, marginal = TRUE)),
    "z_low: a, z_high: b, direction: D <= 1, marginal: TRUE"
  )
  out <- structure(list(test = "Mourifie-Wan (2017)", statistic = 4.78, p_value = 0.02,
                        n_boot = 100, alpha = 0.05, n = 3010, binding = binding),
                   class = "iv_test")
  expect_message(summary(out), "y_lower: 6.21", fixed = TRUE)
  expect_identical(suppressMessages(summary(out)), out)
})
