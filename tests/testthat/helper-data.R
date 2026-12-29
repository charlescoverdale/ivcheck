model_data <- function(n = 1200) {
  set.seed(2)
  j <- sample.int(6, n, TRUE)
  d <- rbinom(n, 1, 0.2 + 0.08 * j)
  w <- ifelse(j == 3, sample(c(0.1, 5), n, TRUE), 1)
  data.frame(y = rnorm(n, d) + 0.5 * (j == 3) * (w > 1), d, j, w,
             jf = factor(j + 100), z = as.integer(j > 3), dl = d == 1,
             court = factor(sample(letters[1:3], n, TRUE)))
}

# For tests of the arithmetic, on designs whose judges are too alike or too small to
# test an instrument well
quiet_testjfe <- function(...) {
  suppressWarnings(iv_testjfe(...), classes = c("ivcheck_weak_judges", "ivcheck_few_cases"))
}
