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
    "p-value: {format_p(x$p_value, digits, x$n_boot)}"
  )
  verdict <- if (is.na(x$p_value)) {
    "p-value unavailable"
  } else if (x$p_value < x$alpha) {
    sprintf("reject IV validity at %s", format_alpha(x$alpha))
  } else {
    sprintf("cannot reject IV validity at %s", format_alpha(x$alpha))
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
    cli::cli_text("Largest violation: {format_binding(object$binding)}")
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
    p_clause(x$p_value %||% NA_real_, 3L, x$n_boot)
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
    cli::cli_text(
      "  {.strong {tab$test[i]}}: ",
      "stat = {format(tab$statistic[i], digits = digits)}, ",
      "{p_clause(tab$p_value[i], digits, x$results[[i]]$n_boot)}, ",
      "{tab$verdict[i]}"
    )
  }
  cli::cli_text("Overall: {x$overall}")
  invisible(x)
}

# Internal: the elements of `binding` by name, such as "z_low: 0, y_upper: 7.78".
# Whole numbers may be codes, such as a person's number, so they are not rounded.
format_binding <- function(binding, digits = 3L) {
  binding <- binding[!vapply(binding, function(v) isTRUE(is.na(v)), logical(1))]
  value <- vapply(binding, function(v) {
    if (is.numeric(v)) {
      whole <- v == round(v)
      format(v, digits = if (whole) 15L else digits, scientific = if (whole) FALSE else NA)
    } else {
      as.character(v)
    }
  }, character(1))
  paste0(names(binding), ": ", value, collapse = ", ")
}

# Internal: two decimals, or as many as the level needs: 0.05, 0.10, 0.001
format_alpha <- function(alpha) {
  if (isTRUE(all.equal(alpha, round(alpha, 2)))) sprintf("%.2f", alpha) else format(alpha, digits = 3)
}

# Internal: format a p-value for display. The bootstrap p-values are the
# share of replications at or above the observed statistic, so zero means
# none reached it and the most that can be said is p < 1 / n_boot.
format_p <- function(p, digits = 3L, n_boot = NULL) {
  if (is.null(p) || is.na(p)) return("NA")
  if (p > 0) return(format(p, digits = digits))
  bound <- if (isTRUE(n_boot > 0)) 1 / n_boot else .Machine$double.eps
  paste("<", format(bound, digits = digits))
}

# Internal: "p = 0.034" or "p < 0.001".
p_clause <- function(p, digits = 3L, n_boot = NULL) {
  s <- format_p(p, digits, n_boot)
  if (startsWith(s, "<")) paste("p", s) else paste("p =", s)
}
