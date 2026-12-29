#' Frandsen-Lefgren-Leslie (2023) test for instrument validity in
#' judge-fixed-effects designs
#'
#' Jointly tests the local exclusion and monotonicity assumptions when
#' the instruments are a set of mutually exclusive dummy variables (the
#' leniency-of-assigned-judge design). Supports binary and multivalued
#' discrete treatments. Under exclusion and monotonicity, the per-judge
#' mean outcome `mu_j = E[Y | J = j]` is a function of the per-judge
#' treatment propensities. The default test (`basis_order = 1`) also
#' requires that function to be linear in `P(D = d | J = j)`, which holds
#' when compliers' mean gains do not depend on which judges move them
#' (no sorting on gains). So a rejection is evidence against exclusion,
#' against monotonicity, or against equal gains. It does not by itself show
#' that the instrument is invalid.
#'
#' @inheritParams iv_kitagawa
#' @param z Factor, character or numeric vector that identifies the judge
#'   (or other random-assignment unit), or a matrix of mutually exclusive
#'   dummy variables.
#' @param x Optional numeric vector, matrix, or data frame of covariates,
#'   such as court dummies. If supplied, `y`, `d` and the judge dummies are
#'   all residualised on `x`. Judge contrasts that `x` absorbs drop out of
#'   the statistic and of the degrees of freedom. With a fitted model the default
#'   is the model's own controls, and an `x` given here takes their place.
#' @param weights Optional sampling (survey) weights: a non-negative
#'   numeric vector of length equal to the sample size. Per-judge means of
#'   the outcome and the treatment are weighted means. Each judge's
#'   precision in the fit and in the statistic is its Kish effective
#'   sample size `sum(w)^2 / sum(w^2)`. The reference distribution adds up
#'   the squared contributions of the cases, weights included. If weights depend
#'   on the outcome and a few cases carry most of a judge's weight, the test can
#'   still reject a valid instrument too often. The bootstrap perturbs each row in
#'   proportion to its weight, with Gaussian multipliers when the positive
#'   weights vary (Rademacher otherwise).
#'   Rows with zero weight drop out. Equal weights give the unweighted test.
#' @param method Where the p-value comes from. `"asymptotic"` (default) uses
#'   a formula, and `"bootstrap"` simulates the noise in the judges' means
#'   from the residuals. Both allow the variance of the outcome to differ
#'   between judges (see "Unequal variances"). They give nearly the same
#'   answer, and the formula is much faster.
#' @param basis_order Order of the polynomial basis used to approximate
#'   the outcome / propensity function `phi(p)`, as in the first step of
#'   the semiparametric test in the online appendix of Frandsen, Lefgren and
#'   Leslie (2023). Default `1L` fits a line, which imposes constant treatment
#'   effects.
#'   Values above 1 relax this to `phi(p) = delta_0 + delta_1 p +
#'   delta_2 p^2 + ... + delta_m p^m` and test the joint-zero
#'   restriction on judge residuals under the richer fit. Only binary
#'   treatment is supported when `basis_order > 1`. The slope-bounded
#'   moment-inequality component of the FLL test is not implemented.
#'
#' @return An object of class `iv_test`; see [iv_kitagawa] for element
#'   descriptions. Additional elements:
#'   \item{df}{The two degrees of freedom of the reference distribution (see
#'     "Unequal variances"). `statistic / df[1]` is compared with an F
#'     distribution, which gives `p_value_asymptotic`.}
#'   \item{p_values}{The p-value with each judge's own variance and the one with a
#'     single variance for all (see "Unequal variances"). The larger is
#'     `p_value_asymptotic`, and `statistic`, `df` and `test_slope` belong to it.}
#'   \item{first_stage}{F statistic for whether treatment differs between
#'     judges, allowing for unequal variances. With several treatment levels or
#'     `basis_order` above 1, it is for the combination that differs least.}
#'   \item{n_judges}{Number of distinct judges / assignment groups.}
#'   \item{coef}{Weighted least squares intercept and slope of `mu_j` on `p_j`.
#'     With `x`, the intercept has been taken out and is reported as 0.}
#'   \item{test_slope}{The slope with the largest p-value, at which the
#'     statistic is taken (see "The slope"). It is not an estimate of the effect of
#'     the treatment: with a large violation, or if judges differ little, it can be
#'     anything, even infinite.}
#'   \item{pairwise_late}{`K x K` matrix of pairwise Wald LATE estimates
#'     `(mu_j - mu_k) / (p_j - p_k)`. Under the null with constant
#'     complier effects every entry estimates the same LATE.}
#'   \item{worst_pair}{List identifying the judge pair with the largest
#'     deviation of its Wald LATE from the fitted slope; useful for
#'     diagnosing the source of a rejection.}
#'
#' @details
#' Under the joint null with constant complier effects, each pair of
#' judges `(j, k)` identifies the same LATE via the Wald estimator
#' `(mu_j - mu_k) / (p_j - p_k)`. The main test in Frandsen, Lefgren and
#' Leslie (2023) is nonparametric. Their online appendix adds a
#' semiparametric one, which fits a curve to the judges' means and bounds its
#' slope. The default test here is the special case of that fit in which the
#' curve is a line, without the bound: the Sargan-Hansen
#' overidentification test of "all pairwise LATEs equal". Without
#' constant effects, exclusion and monotonicity imply only that `mu_j`
#' is a function of `p_j`; `basis_order > 1` relaxes the linearity.
#' Under binary treatment with WLS weighting, that overidentification
#' statistic is algebraically the weighted sum of squared residuals from
#' the linear fit `mu_j = alpha + beta * p_j`, divided by a pooled
#' variance estimator. `iv_testjfe` starts from that sum, and differs in the slope
#' and in what the sum is compared with.
#'
#' **The slope.** The judges' means should lie on a line, but its slope is not
#' known. `iv_testjfe` works out a p-value for every slope and reports the largest,
#' so it rejects only if no slope fits. If the instrument is valid, the p-value at
#' the true slope is below 0.05 in about 5 percent of samples, and the largest
#' cannot be below that one. So the test rejects a valid instrument no more often
#' than it should, as far as the approximation under "Unequal variances" holds,
#' however little judges differ. At a given slope and with equal variances the
#' statistic is that of Anderson and Rubin (1949).
#'
#' `fixest::fitstat(m, "sargan")` and `summary()` of an `ivreg` model print the
#' Sargan statistic at the slope of two-stage least squares. That slope treats the
#' judges' propensities as known, although they are estimated too. If judges
#' differ little from each other, and treated people would have had other outcomes
#' than untreated ones anyway, the slope is pulled away from the effect of the
#' treatment. The judges' means then look too far from the line, and the Sargan test
#' rejects valid instruments. Trying every slope avoids that at the price of a
#' degree of freedom, `K - 1` where the Sargan test has `K - 2`. With 20 judges that
#' costs little power, with three to five more: in large samples, where a test with
#' `K - 2` would find a violation 80 percent of the time, this one finds it 76
#' percent of the time with 20 judges, 71 with five and 64 with three.
#'
#' `coef` has the slope of two-stage least squares and `test_slope` the
#' one with the largest p-value. If the instrument is valid and judges differ
#' clearly, the two are nearly the same. `binding` and `worst_pair` are measured
#' from the line of `coef`.
#'
#' **Judges that differ too little.** The test then has nothing to go by: some
#' slope fits almost any violation. `first_stage` measures how much they differ.
#' There is a warning if chance alone would give judges who differ as much in more
#' than 1 in 10,000 samples. That is an F below about 2 with 40 judges, 3 with 20, 6
#' with five and 9 with three. In simulations with 20 or 40 judges, and random direct
#' effects that it finds at least 86 percent of the time if judges differ clearly, it
#' found them 10 to 14 percent of the time with an F of 1.2, 41 to 70 percent with 1.7
#' to 1.8, and 79 to 96 percent with 2.7 to 2.9. With five judges it found effects of
#' that size at most 36 percent of the time however much the judges differ, and with
#' three at most 17.
#'
#' **Unequal variances.** The Sargan test compares that statistic with a
#' chi-squared distribution. This is right only if the outcome varies as much
#' for one judge as for another. It does not if courts differ in how common
#' the outcome is, or if the treatment helps some people more than others. The
#' first p-value here uses the variance of each judge's own cases instead. The
#' statistic is then a weighted sum of chi-squared variables, and an F
#' distribution with the same mean and variance takes its place, as in Box
#' (1954).
#'
#' A judge's own variance can be far too small by chance. If 2 percent of people have
#' the outcome, two judges with 20 cases in three see none of it, and their means look
#' exact. So there is a second p-value, with one variance for all judges, and the larger
#' of the two is reported. The price is power if the outcome really varies much less for
#' the judges who break the rule. In simulations with one judge of 2,000 cases
#' and eight of 100 who broke it, the test nearly always found this if outcomes varied
#' equally, 61 percent of the time if they varied twice as much for the big judge, and hardly
#' ever at three times as much. The first p-value alone found it nearly every time. There is a warning
#' if only the first is below `alpha`.
#'
#' `df` has the two degrees of freedom of the p-value reported. If the variances are equal and
#' judges have many cases, `df[1]` is close to `K - 1`. The derivation is in
#' comments at `jfe_terms()` in `R/jfe_core.R` in the package source.
#'
#' **Covariates.** With `x`, the sum of squares is that of a
#' Sargan test with the judge dummies as instruments and `x` as controls,
#' except for the slope. With court dummies in `x`, judges are compared
#' within courts only: 40 judges in 10 courts leave at most 30 degrees of
#' freedom, not 39. `binding` and `pairwise_late` then refer to outcomes and
#' treatment net of `x`. A model with fixed effects stops with an error: pass
#' them as dummies in `x`. Cases are treated as independent, also when the
#' fitted model has clustered standard errors.
#'
#' **`basis_order` above 1.** The fitted value for a judge is `phi` at an
#' estimated propensity. By the delta method (Frandsen, Lefgren and Leslie
#' 2023, online appendix, Theorem 4), the noise in a judge's residual is that of the mean of
#' `y - phi'(p_j) d`, with the slope at the judge's own propensity. The
#' derivation, also for `x`, is in comments at the top of `R/jfe_core.R`.
#'
#' **How often it rejects a valid instrument.** In simulations at the 5 percent
#' level, 5.7 percent of the time at most in 40 designs with unequal variances,
#' few cases per judge or judges that differ little (2,000 samples each). The Sargan
#' test rejected 26 percent of the time with 100 judges of 50 cases who treat 40 to 60
#' percent of people, 77 percent with large courts where the outcome varies little
#' and small ones where it varies a lot, and 99.9 percent where both come
#' together. In 23 other designs, most of them with covariates, survey weights or
#' three treatment values, `iv_testjfe` rejected at most 5.1 percent of the time
#' (1,000 samples each), and in 31 designs with `basis_order = 2` at most 3.7
#' percent. The bootstrap gives nearly the same p-values and is no safer.
#'
#' **Judges with few cases.** If all judges have few cases, or the outcome is
#' rare or very skewed, the test is cautious: with two cases per judge it hardly ever
#' rejects.
#' If a few judges have few cases, it can reject a valid instrument too often when
#' the outcome varies much more for them than for the others. Beside 19 judges with
#' 200 cases, one with five times the spread led to 17 percent with two cases, 9
#' percent with five and 7 percent with ten. There is a warning if any judge has
#' fewer than ten. With survey weights that is the effective number,
#' `sum(w)^2 / sum(w^2)`, so a judge whose weight lies in a few cases counts as small.
#' Leave those judges out, or pool them. If no judge has a second case the test
#' stops.
#'
#' The returned object includes `pairwise_late`, the `K x K` matrix of
#' pairwise Wald LATE estimates, and `worst_pair`, the judge pair with
#' the largest absolute deviation from the fitted slope. A pair
#' whose Wald LATE deviates far from the common slope is the first
#' place to look when investigating a rejection.
#'
#' **Multivalued treatment.** For `D` with `M + 1` distinct values
#' (`0, 1, ..., M`), the fit becomes a multiple WLS regression of `mu_j`
#' on the `M`-vector `(P(D = 1 | J), ..., P(D = M | J))` and the
#' p-value is the largest over the `M` slopes. This is a direct generalisation of
#' the binary test.
#' Under exclusion and Angrist-Imbens monotonicity, `mu_j` is `E[Y(0)]`
#' plus a sum of one function per margin, each a function of
#' `P(D >= m | J = j)` alone. The linear fit also requires that, on each
#' margin from `m - 1` to `m`, compliers have the same mean gain whichever
#' pair of judges moves them. Gains may differ across margins, and judges
#' may shift different margins. Sorting on gains along any margin makes
#' the test reject a valid design with probability tending to one as
#' judge samples grow, as for binary `D` at `basis_order = 1`;
#' `basis_order > 1` is not yet available to relax this for multivalued
#' `D`. The test also has no power against judges that are ordered
#' differently on different margins (more lenient on `0 -> 1` but
#' stricter on `1 -> 2`) when margin effects are constant, although that
#' violates monotonicity. `pairwise_late` and `worst_pair` are only
#' defined for binary `D` and return `NULL` otherwise.
#'
#' @references
#' Frandsen, B. R., Lefgren, L. J., and Leslie, E. C. (2023). Judging
#' Judge Fixed Effects. *American Economic Review*, 113(1), 253-277.
#' \doi{10.1257/aer.20201860}
#'
#' Anderson, T. W. and Rubin, H. (1949). Estimation of the Parameters of a
#' Single Equation in a Complete System of Stochastic Equations. *The Annals
#' of Mathematical Statistics*, 20(1), 46-63. \doi{10.1214/aoms/1177730090}
#'
#' Box, G. E. P. (1954). Some Theorems on Quadratic Forms Applied in the
#' Study of Analysis of Variance Problems, I. Effect of Inequality of
#' Variance in the One-Way Classification. *The Annals of Mathematical
#' Statistics*, 25(2), 290-302. \doi{10.1214/aoms/1177728786}
#'
#' Imbens, G. W. and Angrist, J. D. (1994). Identification and Estimation
#' of Local Average Treatment Effects. *Econometrica*, 62(2), 467-475.
#' \doi{10.2307/2951620}
#'
#' @family iv_tests
#' @seealso [iv_kitagawa()] for the unconditional binary-treatment test,
#'   [iv_mw()] for the conditional version with covariates, and
#'   [iv_check()] for a one-shot wrapper that runs all applicable tests.
#'
#' @examples
#' \donttest{
#' set.seed(1)
#' n <- 2000
#' judge <- sample.int(20, n, replace = TRUE)
#' d <- rbinom(n, 1, 0.3 + 0.02 * judge)
#' y <- rnorm(n, mean = d)
#' iv_testjfe(y, d, judge, n_boot = 200, parallel = FALSE)
#' }
#'
#' @export
iv_testjfe <- function(object, ...) {
  UseMethod("iv_testjfe")
}

#' @rdname iv_testjfe
#' @export
iv_testjfe.default <- function(object, d, z, x = NULL, n_boot = 1000,
                               alpha = 0.05,
                               method = c("asymptotic", "bootstrap"),
                               weights = NULL,
                               basis_order = 1L,
                               parallel = TRUE, ...) {
  method <- match.arg(method)
  if (!is.numeric(basis_order) || length(basis_order) != 1L ||
      basis_order < 1L || basis_order != as.integer(basis_order)) {
    cli::cli_abort("{.arg basis_order} must be a positive integer.")
  }
  basis_order <- as.integer(basis_order)
  check_settings(n_boot, alpha)
  y <- object
  validate_numeric(y, "y")
  d_info <- validate_treatment_discrete(d, "d", max_levels = 20L)
  d_num <- d_info$d_num
  z_info <- validate_levels(z, "z", max_levels = 500L)
  z_num <- z_info$num
  n <- as.integer(check_lengths(y, d_num, z_num))
  warn_unused(...)

  w <- check_weights(weights, n)
  x_mat <- NULL
  if (!is.null(x)) {
    x_mat <- if (is.matrix(x) || is.data.frame(x)) as.matrix(x) else cbind(x)
    if (nrow(x_mat) != n) {
      cli::cli_abort("{.arg x} must have the same number of rows as {.arg y}.")
    }
    validate_numeric(as.vector(x_mat), "x")
  }
  # A judge whose cases all have zero weight has no mean outcome.
  used <- stats::ave(w, z_num, FUN = sum) > 0
  if (!all(used)) {
    y <- y[used]
    d_num <- d_num[used]
    z_num <- z_num[used]
    w <- w[used]
    if (!is.null(x_mat)) x_mat <- x_mat[used, , drop = FALSE]
    n <- sum(used)
  }

  # Levels do not matter, and very large ones cost digits. The mean outcomes get
  # theirs back at the end.
  origin <- y[1L]
  y <- y - origin
  if (!is.null(x_mat)) x_mat <- sweep(x_mat, 2L, x_mat[1L, ])

  d_vals <- sort(unique(d_num))
  M <- length(d_vals) - 1L
  if (M < 1L) {
    cli::cli_abort("{.arg d} is constant once judges with zero weight are dropped.")
  }
  # user-facing D values
  d_labels <- d_info$original_levels[match(d_vals, sort(unique(d_info$d_num)))]
  judges <- sort(unique(z_num))
  K <- length(judges)

  if (K < 3L) {
    cli::cli_abort(
      "{.fn iv_testjfe} requires at least three distinct judge levels; found {K}."
    )
  }
  if (K <= M + 1L) {
    cli::cli_abort(
      "{.fn iv_testjfe} needs K > M + 1 (K = {K} judges, M = {M} non-zero treatment levels) to have positive degrees of freedom."
    )
  }

  if (basis_order > 1L && M > 1L) {
    cli::cli_abort(c(
      "{.arg basis_order > 1} is only supported for binary treatment.",
      i = "Use {.code basis_order = 1}, which needs constant effects within each treatment margin."
    ))
  }

  # Weighted sums by judge. mu_j and P_j are the judges' weighted means of the
  # outcome and of the treatment indicators, net of `x` if supplied. Their
  # precision is the Kish effective sample size n_eff_j = n_j^2 / sum(w^2):
  # with independent rows and common residual variance sigma^2, a weighted
  # mean of structural residuals has variance sigma^2 / n_eff_j, not
  # sigma^2 / n_j. Without weights both equal the judge's row count.
  judge <- match(z_num, judges)
  set <- jfe_setup(judge, K, w, x_mat)
  # Rows left to measure the variation between cases of the same judge. With
  # none the statistic is infinite, whatever the data.
  n_used <- sum(w > 0)
  if (n_used <= K + ncol(set$qx)) {
    cli::cli_abort(c(
      "{.fn iv_testjfe} needs judges with more than one case: {n_used} case{?s} and {K} judges leave nothing to measure chance differences with.",
      i = "Is the instrument continuous? Cut it into bands first."
    ))
  }
  # With survey weights, by the number of equally weighted cases a judge's are worth
  n_small <- sum(round(set$n_j^2 / set$w2_j, 6) < 10)
  if (n_small > 0L) {
    cli::cli_warn(c(
      "{n_small} of {K} judges {cli::qty(n_small)}{?has/have} fewer than ten cases.",
      "!" = if (n_used < 5 * K) "With so few, {.fn iv_testjfe} misses many violations." else
        "If the outcome varies more for {cli::qty(n_small)}{?that judge/those judges} than for the others, {.fn iv_testjfe} can reject a valid instrument too often.",
      i = "Leave out judges with few cases, or pool them."
    ), class = "ivcheck_few_cases")
  }
  n_j <- set$n_j
  n_eff_j <- n_j^2 / set$w2_j
  d_ind <- vapply(d_vals[-1L], function(v) as.numeric(d_num == v), numeric(n))
  dim(d_ind) <- c(n, M)
  mu_j <- as.numeric(set$moments(y) / n_j)
  P_j <- set$moments(d_ind) / n_j
  if (is.null(x_mat)) {
    e_y <- y - mu_j[judge]
    e_d <- d_ind - P_j[judge, , drop = FALSE]
  } else {
    e_y <- as.numeric(set$within(y))
    e_d <- set$within(d_ind)
  }
  # Judge propensities. With x, the coefficients on the judge dummies in a
  # regression of the treatment on the dummies and demeaned x, as in the
  # paper's treatment of covariates.
  p_j <- if (M == 1L) as.numeric(set$means(d_ind)) else rep(NA_real_, K)
  if (M == 1L && !is.null(set$x_load)) {
    p_j <- p_j - as.numeric(set$x_load %*% crossprod(set$qx, sqrt(w) * d_ind))
  }

  # Fitted part of the moments, one column per coefficient.
  flexible <- basis_order > 1L
  powers <- outer(p_j, seq_len(basis_order), "^")
  fit_part <- if (flexible) powers else P_j
  if (flexible && !is.null(x_mat)) {
    fit_part <- set$moments(powers[judge, , drop = FALSE]) / n_j
  }
  df_test <- set$rank - ncol(fit_part)
  if (df_test < 1L) {
    cli::cli_abort(c(
      "No degrees of freedom left: {.arg x} absorbs all but {set$rank} of the judge contrasts and the fit uses {ncol(fit_part)}.",
      i = "Leave some covariates out, or lower {.arg basis_order}."
    ))
  }

  # `white` maps the K judge means to coordinates with equal, uncorrelated
  # noise. Without x the intercept is one more regressor; with x it has been
  # taken out already.
  if (is.null(x_mat)) {
    white <- function(m) sqrt(n_eff_j) * as.matrix(m)
    const <- orthonormal(white(rep(1, K)))
  } else {
    root <- jfe_whiten(jfe_gram(set), set$w2_j, set$rank)
    white <- function(m) root %*% (n_j * as.matrix(m))
    const <- matrix(0, nrow(root), 0L)
  }
  base <- function(m) {
    m <- white(m)
    m - const %*% crossprod(const, m)
  }
  moments <- base(cbind(mu_j, fit_part))
  # Rounding error alone, if every judge treats the same share, or if `x` holds the
  # treatment itself
  exact <- function(rest, total) rest <= 1e-20 * total
  size <- function(m) colSums(w * as.matrix(m)^2) * sum(n_eff_j) / sum(w)
  if (exact(sum(moments[, 1L]^2), size(y))) moments[, 1L] <- 0
  if (any(exact(colSums(moments[, -1L, drop = FALSE]^2), size(fit_part[judge, , drop = FALSE] + d_ind[, 1L]))) ||
      qr(moments[, -1L, drop = FALSE])$rank < ncol(fit_part)) {
    cli::cli_abort(c(
      "The judges' treatment propensities do not identify the fit.",
      i = "They hardly differ between judges{if (is.null(x_mat)) '' else ', given {.arg x}'}{if (flexible) '. Lower {.arg basis_order}' else ''}."
    ))
  }

  # Residual whose noise enters a judge's mean: y - D b for a line, and
  # y - phi'(p_j) d for a curve, with the slope at the judge's own propensity
  # (see jfe_core.R). One column for y and one for each coefficient.
  d_basis <- if (flexible) {
    sweep(outer(p_j, seq_len(basis_order) - 1L, "^"), 2L, seq_len(basis_order), "*")
  }
  e_y[rep(exact(sum(w * e_y^2), sum(w * y^2)), n)] <- 0
  noise <- cbind(e_y, if (flexible) as.numeric(e_d) * d_basis[judge, , drop = FALSE] else e_d)
  inflate_j <- jfe_inflation(set)
  # Take the line of weighted least squares out of the outcome first, and put it back
  # below. Otherwise a very large effect of the treatment drowns the noise in rounding.
  # Not for a curve with x, where the noise of a fitted term is not a multiple of `noise`.
  line <- unname(qr.coef(qr(moments[, -1L, drop = FALSE]), moments[, 1L]))
  taken <- if (flexible && !is.null(x_mat)) 0 * line else line
  net <- function(m) {
    left <- m[, 1L] - as.numeric(m[, -1L, drop = FALSE] %*% taken)
    if (exact(sum(left^2), sum(m[, 1L]^2))) 0 * left else left
  }
  # The unit of the outcome must not matter, also if it is very large or small
  noise_net <- cbind(net(noise), noise[, -1L, drop = FALSE])
  unit <- c(sqrt(sum(w * noise_net[, 1L]^2) / sum(w)), rep(1, ncol(fit_part)))
  if (unit[1L] == 0) unit[1L] <- 1
  quadratics <- function(pool) {
    jfe_terms(set, base(diag(1 / n_j, K)),
              sweep(cbind(net(moments), moments[, -1L, drop = FALSE]), 2L, unit, "/"),
              sweep(noise_net, 2L, unit, "/"), inflate_j,
              v = as.numeric(e_d[, 1L]), d_basis = d_basis, pool = pool)
  }
  # The slope with the largest p-value, with each judge's own variance and with one
  # variance for all (see jfe_core.R). The larger of the two p-values counts.
  terms <- quadratics(pool = FALSE)
  own <- jfe_search(terms)
  pooled <- jfe_search(quadratics(pool = TRUE))
  best <- if (pooled$log_p > own$log_p) pooled else own
  p_values <- exp(c(judge = own$log_p, pooled = pooled$log_p))
  if (p_values[["judge"]] <= alpha && p_values[["pooled"]] > alpha) {
    cli::cli_warn(c(
      "The outcome varies less for some judges than for the others, and the result depends on whether that is chance.",
      "*" = "With each judge's own variance the p-value is {format.pval(p_values[['judge']], digits = 2, eps = 1e-4)}. With one variance for all it is {format.pval(p_values[['pooled']], digits = 2)}, and that one is reported.",
      i = "If the outcome is rare, or a few cases are very large, those judges may just have none of them. If it really varies less for them, use the first p-value ({.code $p_values})."
    ), class = "ivcheck_variances")
  }
  best$c <- best$c / unit
  best$c[-1L] <- best$c[-1L] - best$c[1L] * taken
  p_value_asy <- exp(best$log_p)
  # On the scale of a chi-squared variable with df[1] degrees of freedom
  T_n <- best$f * best$df1
  # How much the propensities differ between judges, over what chance alone gives:
  # an F statistic, for the combination of the fitted terms that differs least.
  first <- jfe_search(terms, free = 1L + seq_len(ncol(fit_part)))
  first_stage <- first$f
  if (first$log_p > log(1e-4)) {
    cli::cli_warn(c(
      "The judges' treatment propensities differ too little, given their number of cases, to {if (flexible) 'fit a curve through them' else 'say much'} (first-stage F of {format(first_stage, digits = 2)}, p-value {format.pval(exp(first$log_p), digits = 2, eps = 1e-4)}).",
      "!" = "{.fn iv_testjfe} then misses many violations, so a high p-value says little.",
      i = if (flexible) "Lower {.arg basis_order}, or leave out judges with few cases."
    ), class = "ivcheck_weak_judges")
  }

  # Multiplier bootstrap of the judges' (mu, propensity) deviations: each is
  # the multiplier analogue of the weighted mean it perturbs, so the bootstrap
  # noise matches the sampling noise under weights.
  # Multipliers are Rademacher unless the positive weights vary. Then a
  # few large weights can dominate a judge's sum, and a Rademacher sum of
  # a few dominant terms has thinner tails than the normal weighted mean
  # it stands in for, so the bootstrap rejected too often (7.6 percent at
  # nominal 5 with lognormal weights). Gaussian multipliers keep each
  # perturbation normal given the data. Zero-weight rows do not count as
  # variation, so equal weights still give the unweighted test.
  w_pos <- w[is.finite(w) & w > 0]
  gaussian_mult <- length(w_pos) > 0L &&
    (max(w_pos) - min(w_pos)) > 1e-12 * max(w_pos)
  # Residuals within a judge are a little smaller than the noise they stand for.
  e_y_boot <- e_y * sqrt(inflate_j[judge])
  e_d_boot <- e_d * sqrt(inflate_j[judge])
  one_boot <- function() {
    Wv <- if (gaussian_mult) {
      stats::rnorm(n)
    } else {
      sample(c(-1, 1), n, replace = TRUE)
    }
    mu_star <- set$moments(Wv * e_y_boot) / n_j
    if (!flexible) {
      fit_star <- set$moments(Wv * e_d_boot) / n_j
    } else {
      # Delta method again: d(p^k) = k p^(k - 1) dp.
      dp <- set$means(Wv * e_d_boot)
      if (!is.null(set$x_load)) {
        dp <- dp - set$x_load %*% crossprod(set$qx, sqrt(w) * Wv * e_d_boot)
      }
      d_powers <- d_basis * as.numeric(dp)
      fit_star <- if (is.null(x_mat)) d_powers else
        d_powers - set$b %*% crossprod(set$b, d_powers) / n_j
    }
    # The noise in the statistic, at the slopes of the test
    if (best$trace == 0) return(0)
    sum((base(cbind(mu_star, fit_star)) %*% best$c)^2) / best$trace * best$df1
  }
  boot_stats <- par_boot(n_boot, one_boot, parallel)

  p_value_boot <- if (length(boot_stats) > 0L && !is.na(T_n)) {
    # Resampling a judge's own cases misses rare events just as their variance does
    max(mean(boot_stats >= T_n, na.rm = TRUE), exp(pooled$log_p))
  } else {
    NA_real_
  }

  p_value <- switch(method,
    asymptotic = p_value_asy,
    bootstrap = p_value_boot
  )

  # From here on judges carry the user's own names. mu and p in `binding` are
  # net of x if supplied.
  judges <- level_label(judges, z_info)
  if (M == 1L && !flexible) p_j <- P_j[, 1L]

  # Which judges fit worst is measured from the line of weighted least squares. The
  # slope of the test gives way to a violation: with a large one it can run off to
  # where every judge looks far from the line.
  resid_j <- mu_j - as.numeric(fit_part %*% line)
  alpha_hat <- if (is.null(x_mat)) sum(n_eff_j * resid_j) / sum(n_eff_j) else 0
  resid_j <- resid_j - alpha_hat
  if (is.null(x_mat)) {
    alpha_hat <- alpha_hat + origin
    mu_j <- mu_j + origin
  }
  slope_names <- if (flexible) paste0("delta_p", seq_len(basis_order)) else
    if (M > 1L) paste0("beta_d", d_labels[-1L]) else "slope"

  binding_j <- if (all(is.finite(resid_j))) {
    idx <- which.max(abs(resid_j))
    if (M == 1L) {
      list(judge = judges[idx], mu = mu_j[idx], p = p_j[idx],
           residual = resid_j[idx])
    } else {
      list(judge = judges[idx], mu = mu_j[idx],
           residual = resid_j[idx])
    }
  } else {
    NULL
  }

  # Pairwise Wald LATE matrix (binary D only). Under binary treatment,
  # each pair of judges identifies the common complier LATE via
  # (mu_j - mu_k) / (p_j - p_k). Not defined for multivalued D; NULL is
  # returned in that case.
  if (M == 1L && basis_order == 1L) {
    pairwise_late <- matrix(NA_real_, nrow = K, ncol = K,
                            dimnames = list(judges, judges))
    for (i in seq_len(K)) {
      for (k2 in seq_len(K)) {
        if (i == k2) next
        dp <- p_j[i] - p_j[k2]
        if (abs(dp) > 1e-8) {
          pairwise_late[i, k2] <- (mu_j[i] - mu_j[k2]) / dp
        }
      }
    }
    late_dev <- pairwise_late - line
    late_dev[!is.finite(late_dev)] <- NA_real_
    dp_mat <- outer(p_j, p_j, "-")
    late_dev[abs(dp_mat) < 0.01] <- NA_real_
    worst_pair <- if (any(!is.na(late_dev))) {
      pos <- which.max(abs(late_dev))
      r <- ((pos - 1L) %% K) + 1L
      c <- ((pos - 1L) %/% K) + 1L
      list(
        judge_j = judges[r], judge_k = judges[c],
        late_jk = pairwise_late[r, c],
        deviation_from_beta = late_dev[r, c]
      )
    } else {
      NULL
    }
  } else {
    pairwise_late <- NULL
    worst_pair <- NULL
  }

  structure(
    list(
      test = "Frandsen-Lefgren-Leslie (2023)",
      statistic = T_n,
      p_value = p_value,
      p_value_asymptotic = p_value_asy,
      p_value_bootstrap = p_value_boot,
      method = method,
      alpha = alpha,
      n_boot = n_boot,
      boot_stats = boot_stats,
      binding = binding_j,
      pairwise_late = pairwise_late,
      worst_pair = worst_pair,
      coef = c(intercept = alpha_hat, stats::setNames(line, slope_names)),
      test_slope = stats::setNames(-best$c[-1L] / best$c[1L], slope_names),
      df = c(best$df1, best$df2),
      p_values = p_values,
      first_stage = first_stage,
      n_judges = K,
      n_treatment_levels = M + 1L,
      basis_order = basis_order,
      n = n,
      call = sys.call()
    ),
    class = "iv_test"
  )
}

#' @rdname iv_testjfe
#' @export
iv_testjfe.fixest <- function(object, x = NULL, n_boot = 1000,
                              alpha = 0.05,
                              method = c("asymptotic", "bootstrap"),
                              weights = NULL,
                              basis_order = 1L,
                              parallel = TRUE, ...) {
  method <- match.arg(method)
  yz <- extract_iv_data(object)
  iv_testjfe.default(
    object = yz$y, d = yz$d, z = yz$z, x = x %||% yz$x,
    n_boot = n_boot, alpha = alpha, method = method,
    weights = weights %||% yz$weights, basis_order = basis_order,
    parallel = parallel, ...
  )
}

#' @rdname iv_testjfe
#' @export
iv_testjfe.ivreg <- iv_testjfe.fixest
