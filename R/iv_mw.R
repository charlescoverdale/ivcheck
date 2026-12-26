#' Mourifie-Wan (2017) test for instrument validity
#'
#' Tests the inequalities of Kitagawa (2015) and Mourifie and Wan (2017)
#' for instrument validity. Without covariates `x`, `iv_mw` gives the same
#' result as the variance-weighted `iv_kitagawa`. With a covariate, the
#' inequalities must hold at every value of `x`. `iv_mw` then estimates
#' the joint distribution of the outcome and the treatment given `x` in
#' each instrument cell by series regression, and looks for the largest
#' violation relative to its standard error over intervals of the outcome
#' and values of `x`, and in the average over `x`.
#'
#' @inheritParams iv_kitagawa
#' @param d Binary 0/1 treatment vector (default method only).
#' @param x Optional covariate: a numeric vector, or a matrix or data frame
#'   with one column. More than one column stops with an error (see
#'   "Several covariates" below). If `NULL`, the test is unconditional.
#' @param weights Optional survey weights, as in [iv_kitagawa()]. Used only
#'   without `x`. With `x` they are ignored, with a warning.
#' @param basis_order Polynomial order of the series regressions. Default
#'   `3L` (cubic). Set to `"auto"` to select the order by 5-fold
#'   cross-validation over the candidates 2, 3, 4, 5 with squared-error
#'   loss on the indicator regression. The statistic at the selected order
#'   is then compared with the largest bootstrap statistic over all four
#'   orders, which allows for the selection and is mildly conservative.
#'   Runtime with `"auto"` is approximately four times the fixed-order
#'   path.
#' @param x_grid_size Number of quantile points of `x`, from the 10th to
#'   the 90th percentile, at which to evaluate the inequalities. Default 20.
#' @param y_grid_size Number of cut points of `y` between which intervals
#'   are formed. Default 50. All distinct values are used if there are no
#'   more than this.
#' @param adaptive Logical. If `TRUE` (default), the bootstrap leaves out
#'   inequalities that are clearly slack: those whose observed studentised
#'   value is below `-kappa_n`, with `kappa_n = sqrt(log(log(n)))`, in the
#'   style of Andrews and Soares (2010). If `FALSE`, it uses all of them.
#' @param grid Deprecated. Ignored; use `y_grid_size` and
#'   `x_grid_size` instead.
#'
#' @return An object of class `iv_test`; see [iv_kitagawa] for element
#'   descriptions. Additional elements:
#'   \item{conditional}{Logical, whether covariates were supplied.}
#'   \item{kappa_n}{Andrews-Soares tuning parameter used
#'     (`NA` if not applicable).}
#'
#'   With `x`, `binding` gives the instrument values, the treatment status,
#'   the value of `x` and the outcome interval `(y_lower, y_upper]` of the
#'   largest violation. `y` repeats `y_upper`. `x` is `NA` if the largest
#'   violation is in the average over `x`.
#'
#' @details
#' **Statistic with `x`.** For each instrument cell, each treatment status
#' and each interval of the outcome, the indicator
#' `1{y_lower < Y <= y_upper, D = d}` is regressed on a polynomial in `x`.
#' The statistic is the largest violation divided by its
#' heteroscedasticity-robust standard error. As in [iv_kitagawa()], the
#' standard error has a floor: that of an indicator with standard deviation
#' 0.15. Changing the sign of the outcome, or the units of `x`, does not
#' change the result.
#'
#' If the inequalities hold at every `x`, they also hold on average over the
#' sample's distribution of `x`. That average is tested too. It is estimated
#' more precisely than the curves at a single `x`, so conditioning on a
#' covariate that does not matter costs little power compared with
#' [iv_kitagawa()].
#'
#' **Critical values with `x` are not those of the paper**, which uses the
#' intersection bounds of Chernozhukov, Lee, and Rosen (2013). Here the
#' instrument is redrawn for every row from its estimated probability given
#' `x` (a logit on the same polynomial), with outcome, treatment and `x`
#' held fixed, and the whole statistic is recomputed. On the boundary of
#' the null, outcome and treatment are independent of the instrument given
#' `x`, so with a known probability the redrawn statistic would have
#' exactly the distribution of the observed one, in samples of any size.
#' This is the version of Kitagawa's pooled bootstrap that conditions on
#' `x`. The derivation is in comments in `R/mw_core.R` in the package
#' source, with the treatment of more than two instrument values and of the
#' direction of the first stage, which follow [iv_kitagawa()].
#'
#' **Size with `x`.** In 69 simulated designs with a valid instrument the 5
#' percent test rejected at most 6.4 percent of the time (500 samples each,
#' Monte Carlo standard error 1.0). They had 500 or 2,000 cases, 5 to 50
#' percent of them at `z = 1`, continuous, discrete and heavily tied
#' outcomes, no, weak and strong first stages, and instruments that did and
#' did not depend on `x`, some of them through a step that the logit cannot
#' fit. Three instrument values, `basis_order` of 1, 5 and `"auto"`, and
#' 300 cases were checked in nine more designs: at most 4.0 percent (300
#' samples each). The scripts are in `data-raw/size-study` in the package
#' source.
#'
#' **Several covariates.** For a binary instrument, condition on the
#' probability of the instrument given all of them, for example the fitted
#' values of `glm(z ~ x1 + x2, family = binomial)`. Given that probability,
#' the covariates have the same distribution in both instrument cells
#' (Rosenbaum and Rubin 1983). So if the inequalities hold given the
#' covariates, they hold given the probability. An index that predicts the
#' treatment does not have this property.
#'
#' @references
#' Mourifie, I. and Wan, Y. (2017). Testing Local Average Treatment
#' Effect Assumptions. *Review of Economics and Statistics*, 99(2),
#' 305-313. \doi{10.1162/REST_a_00622}
#'
#' Chernozhukov, V., Lee, S., and Rosen, A. M. (2013). Intersection
#' Bounds: Estimation and Inference. *Econometrica*, 81(2), 667-737.
#' \doi{10.3982/ECTA8718}
#'
#' Andrews, D. W. K. and Soares, G. (2010). Inference for Parameters Defined
#' by Moment Inequalities Using Generalized Moment Selection.
#' *Econometrica*, 78(1), 119-157. \doi{10.3982/ECTA7502}
#'
#' Rosenbaum, P. R. and Rubin, D. B. (1983). The Central Role of the
#' Propensity Score in Observational Studies for Causal Effects.
#' *Biometrika*, 70(1), 41-55. \doi{10.1093/biomet/70.1.41}
#'
#' Imbens, G. W. and Angrist, J. D. (1994). Identification and Estimation
#' of Local Average Treatment Effects. *Econometrica*, 62(2), 467-475.
#' \doi{10.2307/2951620}
#'
#' @family iv_tests
#' @seealso [iv_kitagawa()] for the unconditional case,
#'   [iv_testjfe()] for the judge-design test, and [iv_check()] for a
#'   one-shot wrapper that runs all applicable tests.
#'
#' @examples
#' \donttest{
#' set.seed(1)
#' n <- 500
#' z <- sample(0:1, n, replace = TRUE)
#' d <- rbinom(n, 1, 0.3 + 0.4 * z)
#' y <- rnorm(n, mean = d)
#' iv_mw(y, d, z, n_boot = 200, parallel = FALSE)
#' }
#'
#' @export
iv_mw <- function(object, ...) {
  UseMethod("iv_mw")
}

#' @rdname iv_mw
#' @export
iv_mw.default <- function(object, d, z, x = NULL,
                          basis_order = 3L,
                          x_grid_size = 20L,
                          y_grid_size = 50L,
                          adaptive = TRUE,
                          grid = NULL,
                          n_boot = 1000, alpha = 0.05,
                          weights = NULL, parallel = TRUE, ...) {
  y <- object
  validate_numeric(y, "y")
  d_num <- validate_binary(d, "d")
  z_info <- validate_levels(z, "z")
  z_num <- z_info$num
  n <- as.integer(check_lengths(y, d_num, z_num))
  warn_unused(...)

  if (!is.null(grid)) {
    cli::cli_warn(
      "The {.arg grid} argument is deprecated; use {.arg x_grid_size} and {.arg y_grid_size}."
    )
  }
  if (!is.null(weights) && !is.null(x)) {
    cli::cli_warn(
      "{.fn iv_mw} ignores {.arg weights} when {.arg x} is supplied: the conditional test is unweighted."
    )
  }

  if (is.null(x)) {
    core <- kitagawa_core_test(y, d_num, z_num, n_boot, parallel,
                               weighting = "variance", weights = weights,
                               z_labels = z_info$labels)
    return(structure(
      list(
        test = "Mourifie-Wan (2017)",
        statistic = core$statistic,
        p_value = core$p_value,
        alpha = alpha,
        n_boot = n_boot,
        boot_stats = core$boot_stats,
        binding = core$binding,
        conditional = FALSE,
        kappa_n = NA_real_,
        reversed = core$reversed,
        n = core$n,
        call = sys.call()
      ),
      class = "iv_test"
    ))
  }

  x_mat <- if (is.matrix(x) || is.data.frame(x)) as.matrix(x) else cbind(x)
  validate_numeric(as.vector(x_mat), "x")
  if (nrow(x_mat) != n) {
    cli::cli_abort("{.arg x} must have the same number of rows as {.arg y}.")
  }
  if (ncol(x_mat) > 1L) {
    cli::cli_abort(c(
      "{.fn iv_mw} supports a single conditioning covariate.",
      i = "Multivariate conditioning requires a tensor-product basis (planned for v0.2.0).",
      i = "With a binary instrument, pass the fitted probability of the instrument given all covariates as {.arg x}. See \"Several covariates\" in {.help iv_mw}."
    ))
  }
  x_num <- as.numeric(x_mat[, 1L])

  use_auto <- identical(basis_order, "auto")
  if (!use_auto) {
    if (!is.numeric(basis_order) || length(basis_order) != 1L ||
        basis_order < 1L || basis_order != as.integer(basis_order)) {
      cli::cli_abort(
        "{.arg basis_order} must be a positive integer or the string {.val auto}."
      )
    }
    basis_order <- as.integer(basis_order)
  }
  orders <- if (use_auto) 2:5 else basis_order
  n_values <- length(unique(x_num))
  if (n_values < 2L) {
    cli::cli_abort(c(
      "{.arg x} is constant, so there is nothing to condition on.",
      i = "Leave {.arg x} out."
    ))
  }
  if (n_values <= max(orders)) {
    cli::cli_abort(c(
      "{.arg x} has {n_values} distinct values, too few for a polynomial of order {max(orders)}.",
      i = "Set {.arg basis_order} to at most {n_values - 1}."
    ))
  }
  cv <- if (use_auto) mw_select_basis_order(y, d_num, z_num, x_num, orders)
  selected <- if (use_auto) cv$selected else basis_order
  core <- mw_clr_test(y, d_num, z_num, x_num, n_boot, parallel,
                      orders = orders, selected = selected,
                      x_grid_size = x_grid_size,
                      y_grid_size = y_grid_size,
                      adaptive = adaptive,
                      z_labels = z_info$labels)

  structure(
    list(
      test = "Mourifie-Wan (2017)",
      statistic = core$statistic,
      p_value = core$p_value,
      alpha = alpha,
      n_boot = n_boot,
      boot_stats = core$boot_stats,
      binding = core$binding,
      conditional = TRUE,
      kappa_n = core$kappa_n,
      basis_order = core$basis_order,
      basis_order_auto = use_auto,
      basis_order_cv = cv,
      post_selection_valid = use_auto,
      reversed = core$reversed,
      n = core$n,
      call = sys.call()
    ),
    class = "iv_test"
  )
}

#' @rdname iv_mw
#' @export
iv_mw.fixest <- function(object, x = NULL,
                         basis_order = 3L, x_grid_size = 20L,
                         y_grid_size = 50L, adaptive = TRUE,
                         grid = NULL, n_boot = 1000, alpha = 0.05,
                         weights = NULL, parallel = TRUE, ...) {
  yz <- extract_iv_data(object)
  iv_mw.default(
    object = yz$y, d = yz$d, z = yz$z,
    x = x %||% yz$x,
    basis_order = basis_order, x_grid_size = x_grid_size,
    y_grid_size = y_grid_size, adaptive = adaptive, grid = grid,
    n_boot = n_boot, alpha = alpha,
    weights = weights %||% yz$weights, parallel = parallel, ...
  )
}

#' @rdname iv_mw
#' @export
iv_mw.ivreg <- iv_mw.fixest
