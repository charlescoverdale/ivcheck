#' Print method for an IV-validity test
#'
#' @param x An object of class `iv_test`.
#' @param digits Number of significant digits to display.
#' @param ... Ignored.
#' @return Invisibly returns `x`.
#' @export
print.iv_test <- function(x, digits = 3L, ...) {
  cli::cli_h1(x$test)
  cli::cli_text("Sample size: {.val {x$n}}")
  cli::cli_text(
    "Statistic: {format(x$statistic, digits = digits)}, ",
    "p-value: {format_p(x$p_value, digits, x$n_boot, x$method)}"
  )
  verdict <- if (is.na(x$p_value)) {
    "p-value unavailable"
  } else if (x$p_value < x$alpha) {
    sprintf("reject IV validity at %.2f", x$alpha)
  } else {
    sprintf("cannot reject IV validity at %.2f", x$alpha)
  }
  cli::cli_text("Verdict: {verdict}")
  invisible(x)
}

#' Summary method for an IV-validity test
#'
#' @param object An object of class `iv_test`.
#' @param ... Ignored.
#' @return Invisibly returns `object`.
#' @export
summary.iv_test <- function(object, ...) {
  print(object)
  if (!is.null(object$binding)) {
    cli::cli_text("Binding pair: {.val {object$binding}}")
  }
  if (!is.null(object$n_judges)) {
    cli::cli_text("Number of judges: {.val {object$n_judges}}")
  }
  cli::cli_text("Bootstrap replications: {.val {object$n_boot}}")
  invisible(object)
}

#' Format method for an IV-validity test
#'
#' Used when an `iv_test` object is included as a column of a data frame
#' or tibble.
#'
#' @param x An object of class `iv_test`.
#' @param ... Ignored.
#' @return A one-line character summary.
#' @export
format.iv_test <- function(x, ...) {
  sprintf(
    "%s: stat = %.3f, %s",
    x$test, x$statistic %||% NA_real_,
    p_clause(x$p_value %||% NA_real_, 3L, x$n_boot, x$method)
  )
}

#' Print method for an iv_check result
#'
#' @param x An object of class `iv_check`.
#' @param digits Number of significant digits.
#' @param ... Ignored.
#' @return Invisibly returns `x`.
#' @export
print.iv_check <- function(x, digits = 3L, ...) {
  cli::cli_h1("IV validity diagnostic")
  tab <- x$table
  for (i in seq_len(nrow(tab))) {
    r <- x$results[[i]]
    cli::cli_text(
      "  {.strong {tab$test[i]}}: ",
      "stat = {format(tab$statistic[i], digits = digits)}, ",
      "{p_clause(tab$p_value[i], digits, r$n_boot, r$method)}, ",
      "{tab$verdict[i]}"
    )
  }
  cli::cli_text("Overall: {x$overall}")
  invisible(x)
}

# Internal: format a p-value for display. The bootstrap p-values are the
# share of replications at or above the observed statistic, so zero means
# none reached it and the most that can be said is p < 1 / n_boot. An
# asymptotic p-value of zero is floating-point underflow.
format_p <- function(p, digits = 3L, n_boot = NULL, method = NULL) {
  if (is.null(p) || is.na(p)) return("NA")
  if (p > 0) return(format(p, digits = digits))
  bootstrap <- !identical(method, "asymptotic") &&
    !is.null(n_boot) && isTRUE(n_boot > 0)
  bound <- if (bootstrap) 1 / n_boot else .Machine$double.eps
  paste("<", format(bound, digits = digits))
}

# Internal: "p = 0.034" or "p < 0.001".
p_clause <- function(p, digits = 3L, n_boot = NULL, method = NULL) {
  s <- format_p(p, digits, n_boot, method)
  if (startsWith(s, "<")) paste("p", s) else paste("p =", s)
}
