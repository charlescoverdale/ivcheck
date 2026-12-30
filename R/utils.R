# Internal helpers (not exported)

`%||%` <- function(a, b) if (is.null(a)) b else a

validate_binary <- function(d, arg = "d") {
  if (!is.numeric(d) && !is.logical(d) && !is.integer(d)) {
    cli::cli_abort("{.arg {arg}} must be numeric, integer, or logical.")
  }
  if (anyNA(d)) {
    cli::cli_abort("{.arg {arg}} contains {.val NA} values.")
  }
  vals <- unique(as.numeric(d))
  if (length(vals) != 2L || !all(vals %in% c(0, 1))) {
    cli::cli_abort(
      "{.arg {arg}} must be a binary 0/1 vector. Found values: {.val {vals}}."
    )
  }
  invisible(as.numeric(d))
}

# Validator for discrete treatment: accepts binary (0/1) or multi-valued
# integer / factor, for iv_kitagawa(). Returns a list with the remapped 0..(k-1) vector and the
# user-facing level labels (needed so binding-direction output reflects
# the user's original D coding rather than the internal remap): the original
# numeric values, or the factor levels that occur in the data.
validate_treatment_discrete <- function(d, arg = "d", max_levels = 20L, unordered = FALSE) {
  if (is.logical(d)) d <- as.numeric(d)
  # Text has no order but the alphabet's, and the test looks at the lowest and highest level
  if (is.character(d) && length(unique(d)) > 2L && !unordered) {
    cli::cli_abort(c(
      "{.arg {arg}} is text, so the order of its values is not known.",
      i = "Give a factor with its levels from least to most, or set {.code treatment_order = \"unordered\"}."
    ))
  }
  info <- validate_levels(d, arg, max_levels, "the test supports up to {max_levels}")
  vals <- sort(unique(info$num))
  list(d_num = as.numeric(match(info$num, vals) - 1L),
       original_levels = info$labels %||% vals)
}

# Validator for a discrete instrument or treatment. A factor becomes its
# position among the levels that occur (unused levels are dropped), and
# `labels` holds those levels, so that output and monotonicity_set can use
# them. A numeric vector is returned as it is, with labels = NULL.
validate_levels <- function(z, arg = "z", max_levels = 50L,
                            too_many = "this test expects a discrete instrument") {
  if (is.matrix(z) || is.data.frame(z)) {
    z <- if (ncol(z) == 1L) as.vector(z[, 1L]) else dummies_to_factor(as.matrix(z))
  }
  if (is.logical(z)) z <- as.numeric(z)
  if (is.character(z)) z <- factor(z)
  if (!is.numeric(z) && !is.factor(z)) {
    cli::cli_abort("{.arg {arg}} must be numeric, character, or a factor.")
  }
  if (anyNA(z)) {
    cli::cli_abort("{.arg {arg}} contains {.val NA} values.")
  }
  labels <- NULL
  if (is.factor(z)) {
    z <- droplevels(z)
    labels <- levels(z)
    z <- as.integer(z)
  }
  k <- length(unique(z))
  if (k < 2L) {
    cli::cli_abort("{.arg {arg}} must take at least two distinct values.")
  }
  if (k > max_levels) {
    cli::cli_abort(paste0("{.arg {arg}} has {k} levels; ", too_many, "."))
  }
  list(num = as.numeric(z), labels = labels)
}

# Mutually exclusive dummy columns to one factor. A row of zeros is the
# omitted category.
dummies_to_factor <- function(m) {
  if (anyNA(m)) cli::cli_abort("The instrument dummies contain {.val NA} values.")
  m <- m + 0
  if (!is.numeric(m) || !all(m %in% c(0, 1)) || any(rowSums(m) > 1)) {
    cli::cli_abort(c(
      "The instrument has {ncol(m)} columns that are not mutually exclusive 0/1 dummies.",
      i = "These tests need one discrete instrument."
    ))
  }
  labels <- colnames(m) %||% as.character(seq_len(ncol(m)))
  code <- as.vector(m %*% seq_len(ncol(m)))
  droplevels(factor(code, levels = 0:ncol(m), labels = c("(omitted)", labels)))
}

validate_discrete <- function(z, arg = "z", max_levels = 50L) {
  invisible(validate_levels(z, arg, max_levels)$num)
}

# The internal code of user-supplied level names; NA where there is none.
level_code <- function(x, info) {
  if (is.null(info$labels)) return(suppressWarnings(as.numeric(as.character(x))))
  match(as.character(x), info$labels)
}

# Arguments caught by `...` have no effect on the test, so say so.
warn_unused <- function(...) {
  extra <- names(list(...))
  if (...length() > 0L) {
    extra <- if (is.null(extra)) rep("", ...length()) else extra
    extra[extra == ""] <- "(unnamed)"
    cli::cli_warn("Ignoring argument{?s} this test does not have: {.arg {extra}}.")
  }
  invisible()
}

validate_numeric <- function(x, arg = "x", allow_na = FALSE) {
  if (!is.numeric(x)) {
    cli::cli_abort("{.arg {arg}} must be a numeric vector.")
  }
  if (!allow_na && anyNA(x)) {
    cli::cli_abort("{.arg {arg}} contains {.val NA} values.")
  }
  if (any(is.infinite(x))) {
    cli::cli_abort(c(
      "{.arg {arg}} contains infinite values.",
      i = "The logarithm of zero is a common cause."
    ))
  }
  invisible(x)
}

# One number within limits. `open` leaves the limits themselves out.
check_number <- function(x, arg, lower = -Inf, upper = Inf, whole = FALSE,
                         open = FALSE) {
  ok <- is.numeric(x) && length(x) == 1L && !is.na(x) &&
    (if (open) x > lower && x < upper else x >= lower && x <= upper) &&
    (!whole || x == round(x))
  if (!ok) {
    what <- if (whole) "one whole number" else "one number"
    range <- if (is.finite(upper)) {
      paste("between", lower, "and", upper)
    } else if (open) {
      paste("above", lower)
    } else {
      paste("of at least", lower)
    }
    cli::cli_abort("{.arg {arg}} must be {what} {range}.")
  }
  invisible(x)
}

check_settings <- function(n_boot, alpha) {
  check_number(n_boot, "n_boot", lower = 0, whole = TRUE)
  check_number(alpha, "alpha", lower = 0, upper = 1, open = TRUE)
  if (n_boot > 0 && alpha * (n_boot + 1) < 1 - 1e-9) {
    cli::cli_warn(c(
      "{n_boot} draw{?s} cannot support a test at the {alpha} level.",
      i = "Set {.arg n_boot} to at least {ceiling(1 / alpha - 1e-9) - 1}."
    ), class = "ivcheck_few_draws")
  }
}

check_lengths <- function(...) {
  args <- list(...)
  lens <- vapply(args, length, integer(1))
  if (length(unique(lens)) != 1L) {
    cli::cli_abort(
      "Input vectors have unequal lengths: {.val {lens}}."
    )
  }
  invisible(lens[1])
}

# Weights scaled to mean one, or ones. Zero weights are allowed.
check_weights <- function(weights, n) {
  if (is.null(weights)) return(rep(1, n))
  if (length(weights) != n) {
    cli::cli_abort("{.arg weights} must have length equal to the sample size.")
  }
  if (!is.numeric(weights) || any(!is.finite(weights)) || any(weights < 0)) {
    cli::cli_abort("{.arg weights} must be finite and non-negative.")
  }
  if (!any(weights > 0)) {
    cli::cli_abort("{.arg weights} must not all be zero.")
  }
  as.numeric(weights) * n / sum(weights)
}
