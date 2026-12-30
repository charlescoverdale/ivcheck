#' Run the IV-validity test that suits a fitted model
#'
#' Works out from the fitted instrumental variable model which test applies,
#' and runs it. If neither does, it stops and says why.
#'
#' Both tests need a binary treatment and one instrument with 2 to 50 values.
#' * Without covariates, it runs Kitagawa's (2015) test: [iv_kitagawa()].
#' * With one covariate, it runs [iv_mw()], which tests the inequalities of
#'   Mourifie and Wan (2017). Without a covariate that would be Kitagawa's
#'   test again.
#' * With several covariates, neither runs. See "Several covariates" in
#'   [iv_mw()].
#' * A model with fixed effects stops too. See "Fixed effects" in [iv_mw()].
#'
#' **Instruments with many values.** The tests compare every pair of values, so
#' they find little when each value has few cases. There is a message if the
#' instrument has 20 values or more. With more than 50, neither test runs. Cut
#' a continuous instrument into four or five bands. If the values are groups of
#' people, such as the judges a case can go to, this package has no test
#' made for that.
#'
#' @param model A fitted IV model from [fixest::feols] or `ivreg::ivreg()`.
#' @param tests `"all"` (the default) for whichever test applies, or the names
#'   of the tests to consider: `"kitagawa"`, `"mw"` or both.
#' @param alpha Significance level for the verdict. Default 0.05.
#' @param n_boot Number of bootstrap replications. Default 1000.
#' @param ... Further arguments, passed to the test if it has them.
#'
#' @return An object of class `iv_check` containing a data frame with one
#'   row per test (test name, statistic, p-value, verdict) plus an
#'   overall verdict string.
#'
#' @examples
#' \donttest{
#' if (requireNamespace("fixest", quietly = TRUE)) {
#'   set.seed(1)
#'   n <- 500
#'   df <- data.frame(
#'     z = sample(0:1, n, replace = TRUE),
#'     x = rnorm(n)
#'   )
#'   df$d <- rbinom(n, 1, 0.3 + 0.4 * df$z)
#'   df$y <- rnorm(n, mean = df$d + 0.5 * df$x)
#'   m <- fixest::feols(y ~ x | d ~ z, data = df)
#'   iv_check(m, n_boot = 200)
#' }
#' }
#'
#' @export
iv_check <- function(model, tests = "all", alpha = 0.05,
                     n_boot = 1000, ...) {
  # Validate test names before probing the model, so a mistyped name
  # produces a clean "Unknown test name" error even for inputs that
  # cannot be interrogated.
  if (!identical(tests, "all")) {
    unknown <- setdiff(tests, c("kitagawa", "mw"))
    if (length(unknown) > 0L) {
      cli::cli_abort("Unknown test name{?s}: {.val {unknown}}.")
    }
  }

  # Extract once and reuse for both applicability detection and the
  # X-driven-drop diagnostics below.
  if (!inherits(model, c("fixest", "ivreg"))) {
    cli::cli_abort(c(
      "Could not detect an applicable IV-validity test for this model.",
      "i" = "The model does not appear to be an IV model.",
      "i" = "Supported: {.fn fixest::feols} with formula {.code y ~ x | d ~ z} or {.fn ivreg::ivreg}."
    ))
  }
  yz <- tryCatch(extract_iv_data(model), error = function(e) {
    cli::cli_abort("Could not detect an applicable IV-validity test for this model.",
                   parent = e)
  })
  applicable <- detect_applicable_tests(model, yz)
  n_values <- length(unique(stats::na.omit(yz$z)))
  if (n_values > 50L) {
    cli::cli_abort(c(
      "No IV-validity test applies: the instrument has {n_values} values, and the tests take at most 50.",
      "i" = "Cut a continuous instrument into four or five bands and refit the model.",
      "i" = "If the values are groups of people, such as judges, {.pkg ivcheck} has no test made for that."
    ))
  }

  # Tell the user when X presence has pruned a test, so the absence of
  # a row in the result table is explained rather than mysterious.
  # Issued before the no-applicable-tests abort so an empty result with
  # multivariate X carries its own explanation.
  has_x <- !is.null(yz) && !is.null(yz$x)
  has_multi_x <- has_x && is.matrix(yz$x) && ncol(yz$x) > 1L
  is_binary_d_local <- !is.null(yz) &&
    length(unique(stats::na.omit(yz$d))) == 2L
  if (has_x && is_binary_d_local && !("kitagawa" %in% applicable)) {
    cli::cli_inform(c(
      i = "Kitagawa test skipped: fitted model has exogenous controls and {.fn iv_kitagawa} is unconditional.",
      i = "The conditional Mourifie-Wan test is the right object here."
    ))
  }
  if (has_multi_x && is_binary_d_local && !("mw" %in% applicable)) {
    cli::cli_inform(c(
      i = "Mourifie-Wan test skipped: the conditional path takes one control, and this model has {ncol(yz$x)}.",
      i = "With a binary instrument, refit with one control: the fitted probability of the instrument given all of them. See \"Several covariates\" in {.help iv_mw}."
    ))
  }

  if (length(applicable) == 0L) {
    # Say why nothing runs. A binary-treatment IV model with several controls
    # is a supported model whose tests were all pruned, which is a different
    # message from a model that is not an IV fit at all.
    if (has_multi_x && is_binary_d_local) {
      cli::cli_abort(c(
        "No IV-validity test applies to a model with {ncol(yz$x)} exogenous controls.",
        "i" = "Kitagawa is unconditional and the conditional Mourifie-Wan test takes one control.",
        "i" = "With a binary instrument, refit with one control: the fitted probability of the instrument given all of them. See \"Several covariates\" in {.help iv_mw}."
      ))
    }
    cli::cli_abort(c(
      "Could not detect an applicable IV-validity test for this model.",
      "i" = "The treatment is not binary.",
      "i" = "Supported: {.fn fixest::feols} with formula {.code y ~ x | d ~ z} or {.fn ivreg::ivreg}."
    ))
  }

  if (identical(tests, "all")) {
    tests <- applicable
  } else {
    if ("mw" %in% tests && "kitagawa" %in% applicable) {
      cli::cli_inform(c(i = "Without a covariate {.fn iv_mw} is Kitagawa's test, so that is what is run."))
      tests <- unique(replace(tests, tests == "mw", "kitagawa"))
    }
    dropped <- setdiff(tests, applicable)
    if (length(dropped) > 0L) {
      cli::cli_warn(
        "Requested test{?s} {.val {dropped}} not applicable to this model; skipping."
      )
      tests <- intersect(tests, applicable)
    }
  }

  if (n_values >= 20L && length(tests) > 0L) {
    cli::cli_inform(c(
      i = "The instrument has {n_values} values. The test compares every pair of them: this is slow, and finds little if each value has few cases."
    ))
  }

  # Each test gets the extra arguments it has. One that no test has is
  # reported rather than dropped.
  extra <- list(...)
  accepts <- lapply(
    list(kitagawa = iv_kitagawa.default, mw = iv_mw.default)[tests],
    function(f) setdiff(names(formals(f)), c("object", "d", "z", "..."))
  )
  unknown <- setdiff(names(extra), unlist(accepts))
  if (length(unknown) > 0L) {
    cli::cli_warn("Ignoring argument{?s} that none of the tests run has: {.arg {unknown}}.")
  }
  results <- list()
  runners <- list(kitagawa = iv_kitagawa, mw = iv_mw)
  for (name in intersect(names(runners), tests)) {
    args <- extra[names(extra) %in% accepts[[name]]]
    results[[name]] <- do.call(
      runners[[name]], c(list(model, n_boot = n_boot, alpha = alpha), args)
    )
  }

  tab <- data.frame(
    test      = vapply(results, function(r) r$test, character(1)),
    statistic = vapply(results, function(r) r$statistic, numeric(1)),
    p_value   = vapply(results, function(r) r$p_value, numeric(1)),
    verdict   = vapply(results, function(r) {
      verdict_label(r$p_value, alpha)
    }, character(1)),
    row.names = NULL,
    stringsAsFactors = FALSE
  )

  overall <- overall_verdict(tab$p_value, alpha)

  structure(
    list(
      table = tab,
      results = results,
      alpha = alpha,
      overall = overall,
      call = sys.call()
    ),
    class = "iv_check"
  )
}

# Internal: decide which tests make sense for a given fitted model.
# Filters by treatment binarity, number of instrument values and X
# presence. iv_kitagawa is unconditional, so it drops out as soon
# as the model carries any exogenous control; iv_mw currently supports
# 0 or 1 controls only, so it drops out under multivariate X.
detect_applicable_tests <- function(model, yz = NULL) {
  if (is.null(yz)) {
    yz <- tryCatch(extract_iv_data(model), error = function(e) NULL)
  }
  if (is.null(yz)) return(character(0))
  is_binary_d <- length(unique(stats::na.omit(yz$d))) == 2L
  has_x <- !is.null(yz$x)
  has_multi_x <- has_x && is.matrix(yz$x) && ncol(yz$x) > 1L
  # iv_kitagawa() and iv_mw() stop above 50 instrument values.
  few_z <- length(unique(yz$z)) <= 50L
  out <- character(0)
  if (is_binary_d && few_z && !has_x) out <- c(out, "kitagawa")
  # Without a covariate iv_mw() is iv_kitagawa().
  if (is_binary_d && few_z && has_x && !has_multi_x) out <- c(out, "mw")
  out
}

verdict_label <- function(p, alpha) {
  if (is.na(p)) return(NA_character_)
  if (p < alpha) "reject" else "pass"
}

overall_verdict <- function(p_values, alpha) {
  if (all(is.na(p_values))) return("inconclusive (no test implemented)")
  if (any(p_values < alpha, na.rm = TRUE)) {
    sprintf("reject IV validity at %s.", format_alpha(alpha))
  } else {
    sprintf("cannot reject IV validity at %s.", format_alpha(alpha))
  }
}
