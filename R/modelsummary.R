# broom::glance() methods, registered in .onLoad (zzz.R) when broom is
# installed. modelsummary() cannot read the results: it also needs a table of
# coefficients, which a test does not have. vignette("with-fixest") shows how to
# add a p-value to a modelsummary table by hand.

glance_iv_test <- function(x, ...) {
  data.frame(
    test = x$test,
    statistic = x$statistic %||% NA_real_,
    p.value = x$p_value %||% NA_real_,
    n = x$n %||% NA_integer_
  )
}

glance_iv_check <- function(x, ...) {
  x$table
}
