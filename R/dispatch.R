# Shared helpers for extracting (y, d, z, x, weights) from fitted IV model
# objects. Internal only; S3 dispatch within the package namespace.

#' @noRd
extract_iv_data <- function(object) {
  UseMethod("extract_iv_data")
}

#' @noRd
#' @exportS3Method NULL
extract_iv_data.default <- function(object) {
  cli::cli_abort(
    c(
      "No {.fn extract_iv_data} method for objects of class {.cls {class(object)[1]}}.",
      i = "Supported classes: {.cls fixest}, {.cls ivreg}. Or use the default method with raw vectors."
    )
  )
}

#' @noRd
#' @exportS3Method NULL
extract_iv_data.fixest <- function(object) {
  if (!requireNamespace("fixest", quietly = TRUE)) {
    cli::cli_abort("Package {.pkg fixest} is required for this method.")
  }
  # Detect IV models robustly across fixest versions. The `iv` flag has
  # existed since fixest 0.10, but some versions leave it unset on the
  # fitted object while still populating the first-stage list, the
  # endogenous-names vector, or the IV slot of `fml_all`. Any of these
  # being present is a reliable indicator that the user fit an IV model.
  is_iv <- isTRUE(object$iv) ||
    !is.null(object$iv_first_stage) ||
    !is.null(object$iv_endo_names) ||
    !is.null(object$fml_all$iv)
  if (!is_iv) {
    cli::cli_abort(
      c(
        "Model is not an IV model.",
        i = "Use {.code feols(y ~ x | d ~ z, data)} syntax to fit an IV model."
      )
    )
  }
  if (length(object$fixef_vars) > 0L) {
    cli::cli_abort(c(
      "{.pkg ivcheck} does not support models with fixed effects.",
      i = "The tests need the values of the instrument, and subtracting group means destroys them.",
      i = "If every group has at least five rows, {.fn iv_mw} can compare rows within groups. See \"Fixed effects\" in {.help iv_mw}."
    ))
  }
  if (length(object$iv_endo_names) != 1L) {
    cli::cli_abort(
      "{.pkg ivcheck} supports exactly one endogenous treatment; model has {length(object$iv_endo_names)}."
    )
  }
  abort_if_offset(object$offset)
  # fixest 0.13 and later name the type of standard errors here.
  se_type <- tryCatch(attr(stats::vcov(object), "vcov_type"), error = function(e) NULL)
  if (any(grepl("cluster", se_type, ignore.case = TRUE))) {
    cli::cli_inform(c(
      i = "The model has clustered standard errors. The tests in {.pkg ivcheck} treat rows as independent.",
      i = "If rows of a cluster share shocks, a valid instrument can be rejected too often."
    ))
  }
  # fixest stores none of the variables. It rebuilds them from the data frame,
  # which may have changed since. They must reproduce the stored first and
  # second stage, or the model cannot be tested.
  fs <- object$iv_first_stage[[1L]]
  rebuilt <- function(type) {
    v <- tryCatch(stats::model.matrix(object, type = type), error = function(e) NULL)
    if (NCOL(v) == 1L) as.numeric(v) else numeric(0)
  }
  y <- rebuilt("lhs")
  d <- rebuilt("iv.endo")
  # Fit plus residual serves as a check only. It differs from the variable by
  # rounding, and by the same amount in all rows with the same fit. That splits
  # one value of the outcome in two, one for each value of the instrument, which
  # looks like a violation.
  # `residuals` are y less the fit at the actual treatment; `fitted.values`
  # and `iv_residuals` both belong to the fit at the predicted treatment.
  matches <- function(v, fit, residual) {
    length(v) > 0L && length(v) == length(fit) &&
      (is.null(residual) || isTRUE(all.equal(v, as.numeric(fit + residual), tolerance = 1e-6)))
  }
  # If the instrument is nested in a control (villages in districts), their dummies
  # are collinear, and fixest drops some of either from its first stage. Ask for all.
  columns <- function(type) {
    m <- tryCatch(stats::model.matrix(object, type = type, collin.rm = FALSE), error = function(e) NULL)
    if (NROW(m) == length(d)) m
  }
  gives <- function(m, b, fitted) {
    !is.null(m) && all(names(b) %in% colnames(m)) &&
      isTRUE(all.equal(as.numeric(m[, names(b), drop = FALSE] %*% b), as.numeric(fitted),
                       tolerance = 1e-6))
  }
  first <- columns("iv.rhs1")
  exogenous <- columns("iv.exo")
  second <- cbind(exogenous, as.numeric(fs$fitted.values))
  colnames(second) <- c(colnames(exogenous), paste0("fit_", object$iv_endo_names))
  same <- matches(d, fs$fitted.values, fs$residuals) &&
    matches(y, object$fitted.values, object$iv_residuals) &&
    gives(first, stats::coef(fs), fs$fitted.values) &&
    gives(second, stats::coef(object), object$fitted.values)
  if (!same) {
    cli::cli_abort(c(
      "Could not recover the data this model was fitted to.",
      i = "The data frame has changed or gone since the fit, the model was fitted with {.code lean = TRUE}, or its formula is of a kind {.pkg ivcheck} cannot rebuild, such as one without an intercept.",
      i = "Refit the model, or call the test on the raw vectors."
    ))
  }
  inst <- columns("iv.inst")
  x_cols <- setdiff(colnames(exogenous), c("(Intercept)", colnames(inst)))
  # The instrument as the user wrote it, to keep its level names in the output.
  original <- tryCatch({
    used <- all.vars(object$fml_all$iv[[3L]])
    if (length(used) == 1L) {
      fixest::fixest_data(object, sample = "estimation")[[used]]
    }
  }, error = function(e) NULL)
  list(
    y = y,
    d = d,
    z = instrument_index(inst, original),
    x = if (length(x_cols) > 0L) exogenous[, x_cols, drop = FALSE] else NULL,
    weights = object$weights
  )
}

#' @noRd
#' @exportS3Method NULL
extract_iv_data.ivreg <- function(object) {
  if (!requireNamespace("ivreg", quietly = TRUE)) {
    cli::cli_abort("Package {.pkg ivreg} is required for this method.")
  }
  if (length(object$endogenous) != 1L) {
    cli::cli_abort(
      "{.pkg ivcheck} supports exactly one endogenous treatment; model has {length(object$endogenous)}."
    )
  }
  abort_if_offset(object$offset)
  mf <- object$model
  if (is.null(mf)) {
    cli::cli_abort(c(
      "Could not recover the data this model was fitted to.",
      i = "Refit without {.code model = FALSE}, or call the test on the raw vectors."
    ))
  }
  term_names <- function(part) attr(object$terms[[part]], "term.labels")
  d_name <- setdiff(term_names("regressors"), term_names("instruments"))
  z_name <- setdiff(term_names("instruments"), term_names("regressors"))
  # If the instrument is nested in a control, ivreg gives no coefficient to some of
  # the dummies. The design matrices still have all of them.
  inst <- stats::model.matrix(object, component = "instruments")
  regressors <- stats::model.matrix(object, component = "regressors")
  exogenous <- intersect(colnames(regressors), colnames(inst))
  x_cols <- setdiff(exogenous, "(Intercept)")
  d <- if (length(d_name) == 1L) mf[[d_name]]
  if (is.null(d)) {
    d <- regressors[, names(object$endogenous)]
  }
  list(
    y = as.numeric(object$y),
    d = if (is.logical(d)) as.numeric(d) else d,
    z = instrument_index(inst[, setdiff(colnames(inst), exogenous), drop = FALSE],
                         if (length(z_name) == 1L) mf[[z_name]]),
    x = if (length(x_cols) > 0L) regressors[, x_cols, drop = FALSE] else NULL,
    weights = object$weights
  )
}

abort_if_offset <- function(offset) {
  if (!is.null(offset) && any(offset != 0)) {
    cli::cli_abort("{.pkg ivcheck} does not support models with an offset.")
  }
}

# One discrete instrument from its columns in the design matrix. `original`
# is the variable behind them. It is used if it splits the rows into the same
# groups, which keeps the user's level names.
instrument_index <- function(columns, original = NULL) {
  columns <- unname_rows(columns)
  if (ncol(columns) == 1L) {
    code <- columns[, 1L]
  } else {
    code <- dummies_to_factor(columns)
  }
  if (is.null(original) || length(original) != length(code) ||
      is.numeric(original) && ncol(columns) == 1L) {
    return(code)
  }
  original <- droplevels(as.factor(original))
  groups <- unique(data.frame(as.character(code), as.character(original)))
  one_to_one <- !anyDuplicated(groups[[1L]]) && !anyDuplicated(groups[[2L]])
  if (one_to_one) original else code
}

unname_rows <- function(m) {
  rownames(m) <- NULL
  m
}
