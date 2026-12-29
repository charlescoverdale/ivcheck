test_that("iv_power returns a data frame with delta and power columns", {
  set.seed(1)
  n <- 200
  z <- sample(0:1, n, replace = TRUE)
  d <- rbinom(n, 1, 0.3 + 0.4 * z)
  y <- rnorm(n, mean = d)
  out <- iv_power(y, d, z, method = "kitagawa", n_sims = 5,
                  delta_grid = c(0, 1), n_boot = 30, parallel = FALSE)
  expect_s3_class(out, "data.frame")
  expect_named(out, c("delta", "power"))
  expect_equal(nrow(out), 2L)
  expect_true(all(out$power >= 0 & out$power <= 1))
})

test_that("iv_power method validation accepts only registered tests", {
  set.seed(1)
  n <- 100
  z <- sample(0:1, n, replace = TRUE)
  d <- rbinom(n, 1, 0.5)
  y <- rnorm(n)
  expect_error(iv_power(y, d, z, method = "banana",
                        n_sims = 5, delta_grid = c(0),
                        n_boot = 20, parallel = FALSE))
})

test_that("iv_power approaches 1 for large deltas (slow test)", {
  skip_on_cran()
  set.seed(1)
  n <- 500
  z <- sample(0:1, n, replace = TRUE)
  d <- rbinom(n, 1, 0.3 + 0.4 * z)
  y <- rnorm(n, mean = d)
  out <- iv_power(y, d, z, method = "kitagawa", n_sims = 30,
                  delta_grid = c(0, 2), n_boot = 100, parallel = FALSE)
  expect_lt(out$power[out$delta == 0], 0.2)
  expect_gt(out$power[out$delta == 2], 0.8)
})

test_that("iv_power keeps the observed instrument cells", {
  set.seed(30)
  z <- sample(rep(0:1, c(180, 20)))
  d <- rbinom(200, 1, 0.4 + 0.2 * z)
  sizes <- NULL
  local_mocked_bindings(iv_kitagawa = function(object, d, z, ...) {
    sizes <<- c(sizes, sum(z == 1))
    list(p_value = 1)
  })
  iv_power(rnorm(200, d), d, z, n_sims = 10, delta_grid = 0, parallel = FALSE)
  expect_identical(unique(sizes), 20L)
})

test_that("iv_power does not depend on how the instrument is coded", {
  set.seed(1)
  z <- sample(0:1, 200, replace = TRUE)
  d <- rbinom(200, 1, 0.3 + 0.4 * z)
  y <- rnorm(200, d)
  power <- function(z, ...) {
    set.seed(2)
    iv_power(y, d, z, n_sims = 20, n_boot = 30, delta_grid = c(0.5, 1), parallel = FALSE, ...)$power
  }
  expect_identical(power(z), power(10 * z + 3))

  # A judge's number is a name
  judge <- sample.int(10, 200, replace = TRUE)
  expect_identical(power(judge, method = "testjfe"), power(judge^3, method = "testjfe"))
})

test_that("iv_power for judges grows with the size of their direct effects", {
  skip_on_cran()
  set.seed(1)
  judge <- rep(1:20, each = 100)
  d <- rbinom(2000, 1, 0.2 + 0.03 * judge)
  out <- iv_power(rnorm(2000, d), d, judge, method = "testjfe", n_sims = 100, n_boot = 0,
                  delta_grid = c(0, 0.1, 0.3), parallel = FALSE)
  expect_lt(out$power[1], 0.15)
  expect_gt(out$power[2], out$power[1])
  expect_gt(out$power[3], 0.95)
})
