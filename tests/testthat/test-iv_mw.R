test_that("iv_mw returns an iv_test object with the right structure", {
  set.seed(1)
  n <- 200
  z <- sample(0:1, n, replace = TRUE)
  d <- rbinom(n, 1, 0.3 + 0.4 * z)
  y <- rnorm(n, mean = d)
  out <- iv_mw(y, d, z, n_boot = 50, parallel = FALSE)
  expect_s3_class(out, "iv_test")
  expect_identical(out$test, "Kitagawa (2015)")
  expect_false(out$conditional)
  expect_true(is.na(out$kappa_n))
})

test_that("iv_mw with x flags conditional = TRUE and reports kappa_n", {
  set.seed(1)
  n <- 300
  z <- sample(0:1, n, replace = TRUE)
  d <- rbinom(n, 1, 0.3 + 0.4 * z)
  y <- rnorm(n, mean = d)
  x <- rnorm(n)
  out <- iv_mw(y, d, z, x = x, n_boot = 50, parallel = FALSE)
  expect_true(out$conditional)
  expect_true(is.numeric(out$kappa_n) && is.finite(out$kappa_n))
})

test_that("iv_mw without x matches iv_kitagawa closely on the same data", {
  set.seed(1)
  n <- 300
  z <- sample(0:1, n, replace = TRUE)
  d <- rbinom(n, 1, 0.3 + 0.4 * z)
  y <- rnorm(n, mean = d)
  r_k  <- iv_kitagawa(y, d, z, n_boot = 100, parallel = FALSE)
  r_mw <- iv_mw(y, d, z, n_boot = 100, parallel = FALSE)
  expect_equal(r_k$statistic, r_mw$statistic)
})

test_that("iv_mw errors when x rows do not match y", {
  set.seed(1)
  n <- 100
  z <- sample(0:1, n, replace = TRUE)
  d <- rbinom(n, 1, 0.5)
  y <- rnorm(n)
  x <- rnorm(50)
  expect_error(iv_mw(y, d, z, x = x, n_boot = 19, parallel = FALSE),
               "same number of rows")
})

test_that("iv_mw statistic and p-value are in valid ranges", {
  set.seed(1)
  n <- 200
  z <- sample(0:1, n, replace = TRUE)
  d <- rbinom(n, 1, 0.3 + 0.4 * z)
  y <- rnorm(n, mean = d)
  out <- iv_mw(y, d, z, n_boot = 50, parallel = FALSE)
  expect_true(out$statistic >= 0)
  expect_true(out$p_value >= 0 && out$p_value <= 1)
})

test_that("iv_mw uses the weights of a fitted model", {
  skip_if_not_installed("ivreg")
  df <- model_data()
  i <- ivreg::ivreg(y ~ d | j, data = df, weights = w)
  # The draws decide which way round each pair is tested, so both need the same ones
  set.seed(1)
  k <- iv_kitagawa(df$y, df$d, df$j, weights = df$w, n_boot = 19, parallel = FALSE)
  set.seed(1)
  m <- iv_mw(i, n_boot = 19, parallel = FALSE)
  expect_equal(m$statistic, k$statistic)
  expect_equal(m$p_value, k$p_value)
})

test_that("an irrelevant covariate does not hide a violation", {
  # Z lowers the outcome of the always-treated, so high outcomes among the
  # treated become rarer. Lower half-lines of Y do not show that.
  set.seed(8)
  n <- 1000
  z <- rbinom(n, 1, 0.5)
  type <- sample(3, n, TRUE)
  d <- ifelse(type == 1, 1, ifelse(type == 2, 0, z))
  y <- rnorm(n, ifelse(type == 1, -1.5 * z, ifelse(type == 2, 0, -3)))
  noise <- rnorm(n)
  p <- function(y, ...) iv_mw(y, d, z, n_boot = 100, parallel = FALSE, ...)$p_value
  expect_lt(p(y), 0.05)
  expect_lt(p(y, x = noise), 0.05)
  expect_lt(p(-y, x = noise), 0.05)
})

test_that("iv_mw explains covariates it cannot use", {
  z <- rep(0:1, 50)
  set.seed(1)
  d <- rbinom(100, 1, 0.5)
  y <- rnorm(100)
  expect_error(iv_mw(y, d, z, x = rep(1, 100)), "constant")
  # Two values are enough. The instrument must vary among rows with the same x.
  expect_no_error(iv_mw(y, d, z, x = rep(0:1, each = 50), n_boot = 20, parallel = FALSE))
  expect_error(iv_mw(y, d, z, x = z), "similar `x`")
})

test_that("the statistic given x is the definition, written out", {
  # Every interval, treatment status and window of x, by hand
  by_hand <- function(y, d, hi, x, n_cuts) {
    o <- order(x, y, d)
    y <- y[o]; d <- d[o]; hi <- hi[o]; x <- x[o]
    centre <- ivcheck:::mw_centre(y, d, x)
    r <- y - ifelse(d == 1, centre[, 2], centre[, 1])
    cuts <- c(-Inf, ivcheck:::symmetric_cuts(r, n_cuts), Inf)
    stratum <- ivcheck:::mw_strata(x, 5)
    block <- ivcheck:::mw_blocks(tabulate(stratum))
    windows <- ivcheck:::mw_windows(max(block))
    out <- numeric(0)
    for (w in seq_len(nrow(windows))) for (treated in 0:1) {
      for (b in 2:length(cuts)) for (a in seq_len(b - 1)) {
        total <- variance <- lowest <- 0
        for (k in which(block >= windows[w, 1] & block <= windows[w, 2])) {
          i <- stratum == k
          event <- r[i] > cuts[a] & r[i] <= cuts[b] & d[i] == treated
          n <- sum(i)
          n1 <- sum(hi[i])
          weight <- n1 * (n - n1) / n
          if (weight == 0) next
          total <- total + weight * (mean(event[!hi[i]]) - mean(event[hi[i]]))
          # Hypergeometric variance of the count in one cell
          variance <- variance + weight * sum(event) * (n - sum(event)) / (n * (n - 1))
          lowest <- lowest + weight * 0.15^2
        }
        sign <- if (treated == 1) 1 else -1
        out <- c(out, if (lowest > 0) sign * total / sqrt(max(variance, lowest)) else 0)
      }
    }
    out
  }
  shapes <- list(function(n) rnorm(n), function(n) sample(5, n, TRUE), function(n) round(rexp(n), 1),
                 function(n) rep(1:2, length.out = n))
  for (s in seq_along(shapes)) {
    set.seed(s)
    n <- c(90, 150, 120, 61)[s]
    x <- shapes[[s]](n)
    z <- rbinom(n, 1, plogis(x - mean(x)))
    d <- rbinom(n, 1, 0.3 + 0.4 * z)
    y <- x^2 + d + rnorm(n)
    if (s == 3) y <- round(y)
    setup <- ivcheck:::mw_setup(y, d, z == 1, x, 5L, 0.15, 5L)
    expected <- by_hand(y, d, z == 1, x, 5L)
    expect_equal(as.vector(setup$xi(setup$is_hi)), expected)
    r <- suppressWarnings(iv_mw(y, d, z, x = x, y_grid_size = 5, n_boot = 0))
    expect_equal(r$statistic, max(0, if (r$reversed) -expected else expected))
  }
})

test_that("the shuffled statistic has the variance it is divided by", {
  set.seed(1)
  n <- 400
  x <- rnorm(n)
  z <- rbinom(n, 1, plogis(x))
  d <- rbinom(n, 1, 0.5)
  s <- ivcheck:::mw_setup(x + rnorm(n), d, z == 1, x, 6L, 0.15, 5L)
  draws <- replicate(4000, s$xi(s$is_hi[order(s$stratum, runif(n))]))
  sd <- apply(draws, 1, stats::sd)
  # One or less: less where the floor applies
  expect_lt(max(sd), 1.06)
  expect_gt(max(sd), 0.97)
  expect_lt(max(abs(rowMeans(draws))), 0.08)
  # Shuffling never moves the instrument between strata
  new <- s$is_hi[order(s$stratum, runif(n))]
  expect_identical(tapply(new, s$stratum, sum), tapply(s$is_hi, s$stratum, sum))
})

test_that("strata keep equal values of x together", {
  expect_equal(ivcheck:::mw_strata(1:12, 5), rep(1:2, c(5, 7)))
  expect_equal(ivcheck:::mw_strata(rep(1:3, c(2, 9, 5)), 5), rep(1:2, c(11, 5)))
  expect_equal(ivcheck:::mw_strata(rep(1, 8), 5), rep(1L, 8))
  expect_equal(ivcheck:::mw_strata(1:3, 5), rep(1L, 3))
  windows <- ivcheck:::mw_windows(8L)
  expect_equal(unname(windows[1, ]), c(1, 8))
  expect_setequal(windows[, 2] - windows[, 1] + 1, c(8, 4, 2, 1))
})

test_that("iv_mw(x = ) does not depend on units, sign or row order", {
  set.seed(2)
  n <- 400
  x <- rexp(n)
  z <- rbinom(n, 1, plogis(x - 1))
  d <- rbinom(n, 1, 0.3 + 0.4 * z)
  y <- 2 * x + d + 1.5 * z * (x > 1) + rnorm(n)
  stat <- function(...) iv_mw(..., n_boot = 0)$statistic
  first <- stat(y, d, z, x = x)
  expect_equal(stat(-y, d, z, x = x), first)
  p <- function(y) {
    set.seed(1)
    iv_mw(y, d, z, x = x, n_boot = 60, parallel = FALSE)$p_value
  }
  expect_equal(p(-y), p(y))
  expect_equal(stat(10 + 5 * y, d, z, x = 1e6 * x - 3), first, tolerance = 1e-6)
  o <- sample(n)
  expect_equal(stat(y[o], d[o], z[o], x = x[o]), first)
  # The violation is where it was put
  b <- iv_mw(y, d, z, x = x, n_boot = 0)$binding
  expect_equal(c(b$z_low, b$z_high), 0:1)
  expect_gte(b$x_upper, 1)
  expect_true(b$x_lower <= b$x && b$x <= b$x_upper && b$y_lower < b$y_upper)
})

test_that("the old settings of iv_mw() are ignored with a warning", {
  set.seed(3)
  z <- rep(0:1, 50)
  d <- rbinom(100, 1, 0.3 + 0.4 * z)
  y <- rnorm(100)
  x <- rnorm(100)
  plain <- iv_mw(y, d, z, x = x, n_boot = 0)
  expect_warning(r <- iv_mw(y, d, z, x = x, basis_order = "auto", x_grid_size = 6, n_boot = 0),
                 "basis_order.*x_grid_size.*no longer used")
  expect_equal(r$statistic, plain$statistic)
})

test_that("iv_mw(x = ) says when hardly any rows can be compared", {
  set.seed(4)
  x <- sort(rnorm(300))
  z <- as.integer(seq_along(x) > 150)
  z[145:155] <- rep(0:1, length.out = 11)
  d <- rbinom(300, 1, 0.3 + 0.4 * z)
  expect_warning(iv_mw(rnorm(300), d, z, x = x, n_boot = 20, parallel = FALSE), "similar `x`")
})

test_that("iv_mw warns when x looks like the number of a small group", {
  set.seed(1)
  village <- rep(1:100, each = 4)
  z <- rbinom(400, 1, 0.5)
  d <- rbinom(400, 1, 0.3 + 0.4 * z)
  y <- rnorm(400, d)
  expect_warning(iv_mw(y, d, z, x = village, n_boot = 20, parallel = FALSE), "two to four rows")
  # Families of one to eight, numbered from 1
  family <- rep(1:100, times = rep(1:8, length.out = 100))[1:400]
  expect_warning(iv_mw(y, d, z, x = family, n_boot = 20, parallel = FALSE), "two to four rows")
  # Groups of two to seven with codes that do not start at 1
  code <- 1000L + rep(1:150, times = rep(2:7, length.out = 150))
  n <- length(code)
  z2 <- rbinom(n, 1, 0.5)
  d2 <- rbinom(n, 1, 0.3 + 0.4 * z2)
  expect_warning(iv_mw(rnorm(n, d2), d2, z2, x = code, n_boot = 20, parallel = FALSE), "two to four rows")
  # Something measured once for each village of three
  expect_warning(iv_mw(y[1:300], d[1:300], z[1:300], x = rep(rnorm(100), each = 3),
                       n_boot = 20, parallel = FALSE), "two to four rows")
  # Groups of five, ages, birth years, an income in whole dollars
  for (x in list(rep(1:80, each = 5), sample(24:34, 400, TRUE), sample(0:99, 400, TRUE),
                 sample(1880:2000, 400, TRUE), round(rlnorm(400, 10)),
                 round(rnorm(400), 1), rnorm(400))) {
    expect_no_warning(iv_mw(y, d, z, x = x, n_boot = 20, parallel = FALSE))
  }
})
