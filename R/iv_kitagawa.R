#' Kitagawa (2015) / Sun (2023) test for instrument validity
#'
#' Tests the joint implication of the local exclusion restriction and the
#' local monotonicity condition in a discrete-instrument setting.
#' Supports binary treatment (Kitagawa 2015), ordered multivalued
#' treatment (Sun 2023 section 3), and unordered multivalued treatment
#' (Sun 2023 section 3.3) under a user-supplied monotonicity set.
#' The null is that the instrument is valid. Under the null, the
#' conditional joint distribution of `(Y, D | Z)` must satisfy the
#' stochastic dominance inequalities of Kitagawa (2015) and, for
#' multivalued `D`, Sun (2023) Lemma 2.1.
#' Rejection is evidence that at least one assumption fails: that the
#' instrument is as good as random, that it affects the outcome only through
#' the treatment, or that it moves nobody the other way.
#'
#' @param object For the default method: a numeric outcome vector.
#'   For the `fixest` and `ivreg` methods: a fitted instrumental variable
#'   model from [fixest::feols] or `ivreg::ivreg()`.
#' @param d Treatment vector (default method only): binary 0/1, or
#'   multivalued (numeric or factor, up to 20 levels). Text with more than two
#'   values has no order, so make it a factor with the levels from least to most.
#' @param z Discrete instrument: numeric, logical, character or factor
#'   (default method only). Cut a continuous instrument into four or five
#'   bands first.
#' @param n_boot Number of bootstrap replications. Default 1000. Use more,
#'   such as 5000, to report a p-value to three decimal places. With 0,
#'   only the statistic is computed. A p-value of 0 means that no draw was as large,
#'   so it is below `1 / n_boot`.
#' @param alpha Significance level for the returned verdict. Default 0.05.
#' @param weighting Test-statistic weighting. `"variance"` (default)
#'   divides each pointwise difference by its plug-in standard error
#'   estimator before taking the sup, as in Kitagawa (2015) equation 2.1.
#'   `"unweighted"` uses the raw positive-part difference, as in the
#'   paper's equation 2.2.
#' @param se_floor Trimming constant `\xi` for the plug-in standard-
#'   error denominator in the variance-weighted form. Default 0.15.
#'   Kitagawa (2015) informally suggests a value between 0.05 and 0.1, and
#'   reports results for 0.07, 0.3 and 1.
#'   With the default bootstrap the size of the test hardly depends on it.
#' @param weights Optional survey weights. A non-negative numeric vector
#'   of length equal to the sample size. Only relative size matters.
#'   Applied to the cell shares, their standard errors and the bootstrap
#'   (see Details). Rows with zero weight are dropped.
#' @param parallel Logical. Spread the work over several cores on POSIX
#'   systems via [parallel::mclapply] where that helps. Default `TRUE`.
#'   [set.seed()] makes p-values reproducible either way.
#' @param treatment_order Either `"ordered"` (default) or `"unordered"`.
#'   Binary `D` is handled identically under both. For multivalued `D`,
#'   `"ordered"` tests Sun (2023) equation 10: the outcome inequalities
#'   at the lowest and highest treatment levels, plus first-order
#'   stochastic dominance of the marginal distribution of `D` across
#'   instrument values (see Details). `"unordered"` requires a
#'   user-specified `monotonicity_set` naming the (level, z_from, z_to)
#'   triples for which `1{D_{z_to} = d} <= 1{D_{z_from} = d}` is
#'   assumed almost surely (Sun 2023 Assumption 2.4(iii)).
#' @param monotonicity_set A `data.frame` with columns `d`, `z_from`,
#'   `z_to` listing the triples that pin down the direction of the
#'   monotonicity restriction for `treatment_order = "unordered"`.
#'   For factors, use the level names. Ignored when
#'   `treatment_order = "ordered"`.
#' @param multiplier Deprecated. `NULL` (default) uses the pooled bootstrap
#'   described in Details. `"rademacher"`, `"gaussian"` or `"mammen"`
#'   bring back the multiplier bootstrap of versions up to 0.1.3, with a
#'   warning. That bootstrap rejects valid instruments far too often when
#'   the instrument cells differ in size.
#' @param ... Further arguments passed to methods. The default method warns
#'   about arguments it does not have.
#'
#' @return An object of class `iv_test` with elements:
#'   \item{test}{`"Kitagawa (2015)"` for binary treatment;
#'     `"Sun (2023)"` for multivalued ordered treatment.}
#'   \item{statistic}{Numeric test statistic: the largest positive
#'     violation, scaled as in Details.}
#'   \item{p_value}{Bootstrap p-value.}
#'   \item{alpha}{Supplied significance level.}
#'   \item{n_boot}{Number of bootstrap replications used.}
#'   \item{boot_stats}{Numeric vector of bootstrap test statistics.}
#'   \item{binding}{List identifying the binding `(z, z', d, y)`
#'     configuration of the observed statistic.}
#'   \item{bootstrap}{`"pooled"`, or `"multiplier"` if `multiplier` was
#'     given.}
#'   \item{reversed}{`TRUE` if, for some pair of instrument values, the
#'     reported result uses the opposite first-stage direction to the one
#'     estimated (see Details).}
#'   \item{n}{Sample size, without zero-weight rows.}
#'   \item{call}{Matched call.}
#'
#' @details
#' For a binary instrument, Kitagawa (2015) equation 2.1 defines the
#' statistic as the max over treatment status `d in {0, 1}` and intervals
#' `[y, y']` with `y <= y'` of the positive-part interval-probability
#' difference, normalised by the binomial-mixture plug-in standard error.
#' With more instrument values, the paper's equation 3.2 also takes the max over
#' neighbouring pairs `(z_low, z_high)`, and this function over all pairs:
#' `T_n = sqrt(n_low * n_high / (n_low + n_high))`
#' `* max [P([y, y'], d | z_low) - P([y, y'], d | z_high)]^+ / sigma_hat`.
#' (The denominator is the pair total, not the full sample size.) The sign flips for
#' `d = 0`. Instrument levels are pre-ordered by first-stage
#' `E_hat[D | Z]` so the inequalities are one-sided and `T_n >= 0`.
#' If the outcome has more than 50 distinct values, the sup is taken over
#' intervals between 50 of its quantiles instead of between all sample
#' points. That can make the statistic smaller than the paper's, never
#' larger.
#'
#' **Critical values.** The default is Algorithm 2.1 of Kitagawa (2015),
#' and Algorithm 3.1 when the instrument has more than two values: both
#' cells of a pair are redrawn from the two cells pooled, and the whole
#' statistic, with its standard errors, is recomputed in each draw. The
#' following goes beyond the paper. The reasoning is set out in comments at
#' the top of `R/kitagawa_core.R` in the package source.
#'
#' * With more than two instrument values, all pairs are compared, not
#'   only neighbouring ones.
#' * For multivalued treatment, whole `(Y, D)` rows are redrawn and all of
#'   Sun's (2023) inequalities are recomputed. Sun's own test is a
#'   different one: the statistic averages over trimming constants and is
#'   scaled in another way, and the bootstrap differs too.
#' * With survey weights, rows are redrawn with probability proportional to
#'   their weight, and each takes a weight drawn at random from its own
#'   instrument cell.
#' * The paper takes the direction of the first stage as known. Here it is
#'   estimated, and a weak first stage is sometimes estimated the wrong way
#'   round, which looks like a violation. Each pair of cells is therefore
#'   tested in both directions, and the one with the larger p-value is
#'   reported. A rejection means that the instrument is not valid in either
#'   direction. With a clear first stage this changes nothing. With no
#'   first stage at all the test rejects well below the nominal rate.
#'
#' **Size and power.** In 135 simulated designs with a valid instrument
#' (5 to 50 percent of 300 to 2,000 cases at `z = 1`; continuous, discrete
#' and heavily tied outcomes; no, weak and strong first stages) the 5
#' percent test rejected at most 5.8 percent of the time (Monte Carlo
#' standard error 1.0). The cost is low power if one cell is small and the
#' first stage weak. With 60 of 600 cases at `z = 1` and 5 percent
#' compliers, a direct effect of 0.8 standard deviations on the
#' always-takers was found in 6 percent of samples; with 200 of 2,000 cases,
#' in 98 percent. An instrument with many values costs power too, because the
#' test compares every pair of them. In 120 samples of 2,000 cases and 20
#' instrument values, with a direct effect on the treated that rises from zero
#' to two standard deviations across the values, it rejected 39 percent of the
#' time. With the values cut into four bands it rejected every time.
#'
#' The default `se_floor` was raised to 0.15 to limit false rejections by the
#' bootstrap used up to version 0.1.3. With the present one, 18 designs with
#' floors from 0.01 to 0.15 gave at most 5.2 percent.
#'
#' **What it does not cover.** Rows are treated as independent: clustering is
#' not allowed for, also when the fitted model has clustered standard errors.
#' A model with fixed effects stops with an error, because the test needs the
#' values of the instrument and subtracting group means destroys them. See
#' "Fixed effects" in [iv_mw()].
#'
#' In 41 more designs of 600 cases (three and five instrument values,
#' ordered and unordered treatment with three values, and survey weights
#' that are uneven, differ between cells or depend on the outcome) all
#' rates but one were at most 5.7 percent (300 samples, Monte Carlo
#' standard error 1.3). The other was 7.7 percent, and 4.7 percent when
#' repeated with 1,000 samples. The scripts are in `data-raw/size-study` in
#' the package source.
#'
#' Weights that are very uneven and depend on the outcome are an exception. In
#' simulated surveys that drew the people in one instrument cell by their outcome,
#' so that 100 rows told about as much as 50 with equal weights, the 5 percent test
#' rejected a valid instrument 11 to 14 percent of the time with 60 to 300 rows in
#' that cell, and 4 percent with 1,500 (1,000 and 400 samples). The bootstrap gives
#' each redrawn row a weight without regard to its outcome. Weights that were uneven at
#' random for always-takers and never-takers, and equal for compliers, whose outcomes
#' differ, gave 10 percent with 60 rows and 5 with 150 or 300. Weights that were uneven
#' at random for everyone gave 3 to 4 percent (1,000 samples).
#'
#' For ordered multivalued `D` with levels `d_min < ... < d_max`, the
#' outcome inequalities apply to the events `D = d_max` (in the role of
#' `d = 1`) and `D = d_min` (in the role of `d = 0`), for every pair of
#' instrument values; the marginal condition
#' `P(D <= c | z_high) <= P(D <= c | z_low)` is checked at every
#' threshold `c` for adjacent pairs (Sun 2023, Lemma 2.1 and equation
#' 10). Interior levels carry no outcome inequality of this form: the
#' instrument can move a complier between two values inside an event such
#' as `D >= 1`, changing its outcome without violating exclusion or
#' monotonicity. Versions up to 0.1.3 also tested such interior events
#' and could reject valid instruments; see `NEWS.md`. The conditions
#' tested are necessary, not sharp.
#'
#' @references
#' Kitagawa, T. (2015). A Test for Instrument Validity. *Econometrica*,
#' 83(5), 2043-2063. \doi{10.3982/ECTA11974}
#'
#' Sun, Z. (2023). Instrument validity for heterogeneous causal effects.
#' *Journal of Econometrics*, 237(2), 105523. \doi{10.1016/j.jeconom.2023.105523}
#'
#' Imbens, G. W. and Angrist, J. D. (1994). Identification and Estimation
#' of Local Average Treatment Effects. *Econometrica*, 62(2), 467-475.
#' \doi{10.2307/2951620}
#'
#' @family iv_tests
#' @seealso [iv_mw()] for the conditional version with a covariate, and
#'   [iv_check()], which picks the test for a fitted model.
#'
#' @examples
#' \donttest{
#' # Valid IV: compliers exist, no violations
#' set.seed(1)
#' n <- 500
#' z <- sample(0:1, n, replace = TRUE)
#' d <- rbinom(n, 1, 0.3 + 0.4 * z)
#' y <- rnorm(n, mean = d)
#' iv_kitagawa(y, d, z, n_boot = 200, parallel = FALSE)
#' }
#'
#' @export
iv_kitagawa <- function(object, ...) {
  UseMethod("iv_kitagawa")
}

#' @rdname iv_kitagawa
#' @export
iv_kitagawa.default <- function(object, d, z, n_boot = 1000, alpha = 0.05,
                                weighting = c("variance", "unweighted"),
                                weights = NULL, parallel = TRUE,
                                se_floor = 0.15,
                                treatment_order = c("ordered", "unordered"),
                                monotonicity_set = NULL,
                                multiplier = NULL, ...) {
  weighting <- match.arg(weighting)
  treatment_order <- match.arg(treatment_order)
  check_settings(n_boot, alpha)
  check_number(se_floor, "se_floor", lower = 0, open = TRUE)
  warn_unused(...)
  if (!is.null(multiplier)) {
    multiplier <- match.arg(multiplier, c("rademacher", "gaussian", "mammen"))
    cli::cli_warn(c(
      "The {.arg multiplier} bootstrap is deprecated and can reject valid instruments far too often.",
      i = "With 10% of 600 observations in one instrument cell it rejects about a third of the time at the 5% level.",
      i = "Leave {.arg multiplier} out to use the bootstrap of Kitagawa (2015)."
    ))
  }
  y <- object
  validate_numeric(y, "y")
  d_info <- validate_treatment_discrete(d, "d", max_levels = 20L,
                                        unordered = treatment_order == "unordered")
  d_num <- d_info$d_num
  z_info <- validate_levels(z, "z")
  check_lengths(y, d_num, z_info$num)

  # Translate the user's treatment and instrument values in
  # monotonicity_set to the internal coding.
  ms_internal <- monotonicity_set
  if (!is.null(ms_internal)) {
    required <- c("d", "z_from", "z_to")
    if (!all(required %in% names(ms_internal))) {
      cli::cli_abort(
        "{.arg monotonicity_set} must have columns {.val {required}}."
      )
    }
    ms_internal <- data.frame(
      d = match(as.character(ms_internal$d),
                as.character(d_info$original_levels)) - 1L,
      z_from = level_code(ms_internal$z_from, z_info),
      z_to = level_code(ms_internal$z_to, z_info)
    )
  }

  core <- kitagawa_core_test(y, d_num, z_info$num, n_boot, parallel,
                             weighting = weighting, weights = weights,
                             se_floor = se_floor,
                             d_labels = d_info$original_levels,
                             z_labels = z_info$labels,
                             treatment_order = treatment_order,
                             monotonicity_set = ms_internal,
                             multiplier = multiplier)

  test_name <- if (core$multivalued) "Sun (2023)" else "Kitagawa (2015)"
  structure(
    list(
      test = test_name,
      statistic = core$statistic,
      p_value = core$p_value,
      alpha = alpha,
      n_boot = n_boot,
      boot_stats = core$boot_stats,
      binding = core$binding,
      weighting = weighting,
      bootstrap = if (is.null(multiplier)) "pooled" else "multiplier",
      multiplier = multiplier %||% NA_character_,
      treatment_order = treatment_order,
      n_treatment_levels = core$n_treatment_levels,
      multivalued = core$multivalued,
      reversed = core$reversed,
      n = core$n,
      call = sys.call()
    ),
    class = "iv_test"
  )
}

#' @rdname iv_kitagawa
#' @export
iv_kitagawa.fixest <- function(object, n_boot = 1000, alpha = 0.05,
                               weighting = c("variance", "unweighted"),
                               weights = NULL, parallel = TRUE,
                               treatment_order = c("ordered", "unordered"),
                               monotonicity_set = NULL,
                               multiplier = NULL, ...) {
  weighting <- match.arg(weighting)
  treatment_order <- match.arg(treatment_order)
  yz <- extract_iv_data(object)
  abort_if_controls_present(yz$x)
  iv_kitagawa.default(
    object = yz$y, d = yz$d, z = yz$z,
    n_boot = n_boot, alpha = alpha, weighting = weighting,
    weights = weights %||% yz$weights, parallel = parallel,
    treatment_order = treatment_order,
    monotonicity_set = monotonicity_set,
    multiplier = multiplier, ...
  )
}

#' @rdname iv_kitagawa
#' @export
iv_kitagawa.ivreg <- iv_kitagawa.fixest

# Internal helper. Aborts when a fitted-model iv_kitagawa dispatch is handed
# a model with exogenous controls, on the basis that iv_kitagawa is
# strictly the unconditional Kitagawa (2015) test and silently dropping X
# would produce the wrong inference when validity is only conditional on X.
abort_if_controls_present <- function(x) {
  if (is.null(x)) return(invisible(NULL))
  n_controls <- if (is.matrix(x)) ncol(x) else 1L
  control_names <- if (is.matrix(x)) colnames(x) else NULL
  detail <- if (!is.null(control_names) && length(control_names) > 0L) {
    sprintf("Your fitted model has %d exogenous control(s): %s.",
            n_controls,
            paste(shQuote(control_names), collapse = ", "))
  } else {
    sprintf("Your fitted model has %d exogenous control(s).", n_controls)
  }
  cli::cli_abort(c(
    "{.fn iv_kitagawa} is the unconditional Kitagawa (2015) test; it does not condition on controls.",
    x = detail,
    i = "Use {.fn iv_mw} on the same model for the conditional Mourifie-Wan (2017) test.",
    i = "To force the unconditional test on these data, call {.fn iv_kitagawa} on raw {.var (y, d, z)} vectors."
  ))
}
