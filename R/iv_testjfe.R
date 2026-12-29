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
#' (no sorting on gains). A rejection is evidence against exclusion,
#' monotonicity, or that homogeneity.
#'
#' @inheritParams iv_kitagawa
#' @param z Factor, character or numeric vector that identifies the judge
#'   (or other random-assignment unit), or a matrix of mutually exclusive
#'   dummy variables.
#' @param x Optional numeric vector, matrix, or data frame of covariates,
#'   such as court dummies. If supplied, `y`, `d` and the judge dummies are
#'   all residualised on `x`. Judge contrasts that `x` absorbs drop out of
#'   the statistic and of the degrees of freedom.
#' @param weights Optional sampling (survey) weights: a non-negative
#'   numeric vector of length equal to the sample size. Per-judge means of
#'   the outcome and the treatment are weighted means. Each judge's
#'   precision in the fit and in the statistic is its Kish effective
#'   sample size `sum(w)^2 / sum(w^2)`, and the residual variance is pooled
#'   with weights `w^2`, so the chi-squared reference holds under survey
#'   weights. Under precision weights (error variance proportional to
#'   `1 / w`) it holds as judge samples grow, but can over-reject mildly
#'   when the weights are very uneven. The bootstrap perturbs each row in
#'   proportion to its weight, with Gaussian multipliers when the positive
#'   weights vary (Rademacher otherwise).
#'   Rows with zero weight drop out. Equal weights give the unweighted test.
#' @param method Reference distribution for the p-value. `"asymptotic"`
#'   (default) uses the chi-squared with `K - (basis_order + 1)`
#'   degrees of freedom (fewer if `x` absorbs judge contrasts). `"bootstrap"` uses the multiplier bootstrap
#'   of the restricted-model residual process. Asymptotic is fast and
#'   accurate for moderate `K`; bootstrap is preferred for small `K`
#'   or if errors are far from normal.
#' @param basis_order Order of the polynomial basis used to approximate
#'   the outcome / propensity function `phi(p)`, as in the first step of
#'   the semiparametric test in the online appendix of Frandsen, Lefgren and
#'   Leslie (2023). Default `1L` reduces to the Sargan-Hansen
#'   overidentification form, which imposes constant treatment effects.
#'   Values above 1 relax this to `phi(p) = delta_0 + delta_1 p +
#'   delta_2 p^2 + ... + delta_m p^m` and test the joint-zero
#'   restriction on judge residuals under the richer fit. The variance of
#'   those residuals uses the slope of `phi` at each judge's own
#'   propensity and may differ between judges (see Details). Only binary
#'   treatment is supported when `basis_order > 1`. The slope-bounded
#'   moment-inequality component of the FLL test is not implemented.
#'
#' @return An object of class `iv_test`; see [iv_kitagawa] for element
#'   descriptions. Additional elements:
#'   \item{n_judges}{Number of distinct judges / assignment groups.}
#'   \item{coef}{Fitted weighted-LS slope and intercept of `mu_j` on `p_j`.
#'     With `x`, the intercept has been taken out and is reported as 0.}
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
#' test is algebraically the weighted sum of squared residuals from
#' the linear fit `mu_j = alpha + beta * p_j`, divided by a pooled
#' variance estimator. `iv_testjfe` computes this quadratic form and,
#' by default, compares to a chi-squared distribution with `K - 2`
#' degrees of freedom. The multiplier
#' bootstrap of the restricted residual process is available via
#' `method = "bootstrap"` for small-K robustness.
#'
#' **Covariates.** With `x` and equal weights, the default test is the
#' Sargan test of two-stage least squares with the judge dummies as
#' instruments and `x` as controls, except that the residual variance is
#' the one within judges. With court dummies in `x`, judges are compared
#' within courts only: 40 judges in 10 courts leave 29 degrees of freedom,
#' not 38. `binding` and `pairwise_late` then refer to outcomes and
#' treatment net of `x`. A model with fixed effects stops with an error: pass
#' them as dummies in `x`. Cases are treated as independent, also when the
#' fitted model has clustered standard errors.
#'
#' **`basis_order` above 1.** The fitted value for a judge is `phi` at an
#' estimated propensity. By the delta method (Frandsen, Lefgren and Leslie
#' 2023, online appendix, Theorem 4), the noise in a judge's residual is that of the mean of
#' `y - phi'(p_j) d`, with the slope at the judge's own propensity. Its
#' variance differs between judges. Under the null it depends on the judge
#' only through the propensity, so it is fitted as a polynomial in `p_j`
#' of order `basis_order`, and the fit is repeated with those variances as
#' weights. The derivation, also for `x`, is in comments at the top of
#' `R/jfe_core.R` in the package source.
#'
#' **Note on finite-sample size.** Per-judge propensities `p_j` enter
#' the test as estimated regressors. At modest per-judge sample sizes
#' (`n_j` below a few hundred), finite-sample binomial noise in
#' `hat p_j` compresses the distribution of the test statistic below
#' the asymptotic chi-squared reference, producing a test that is
#' mildly conservative at nominal 5 percent. Empirical size at
#' `K = 20`, `N = 3000` is 3.9 percent under the asymptotic method
#' and 4.3 percent under the bootstrap. In 14 designs with `x`, most with
#' 40 judges of 50 cases each, the asymptotic method rejected 3.8 to 6.5
#' percent of the time (1,000 samples, Monte Carlo standard error 0.7). The
#' bootstrap rejected 5.0 to 7.0 percent in four designs of that size, so it
#' is no safer when judges have few cases. `basis_order = 2` rejected 3.6 to 6.3 percent of the time in
#' most designs (1,000 samples). It rejected 9.8 percent with 50 cases per
#' judge, and 7.8 percent with 200, where the outcome has little noise of
#' its own and gains vary strongly with the propensity.
#'
#' With fewer than five cases per judge the test rejects too often, and it
#' gives a warning: 14 percent of the time with 100 judges of two cases, and
#' 10 percent with three (500 samples). Leave out judges with few cases, or
#' pool them. If no judge has a second case the test stops.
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
#' statistic is compared to `chi^2_{K - M - 1}`. This is a direct
#' generalisation of the binary statistic; no published proof covers it.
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
  # none the statistic is infinite, whatever the data. With few the
  # chi-squared reference ignores the noise in the variance estimate.
  n_used <- sum(w > 0)
  if (n_used <= K + ncol(set$qx)) {
    cli::cli_abort(c(
      "{.fn iv_testjfe} needs judges with more than one case: {n_used} case{?s} and {K} judges leave nothing to measure chance differences with.",
      i = "Is the instrument continuous? Cut it into bands first."
    ))
  }
  if (n_used < 5 * K) {
    cli::cli_warn(c(
      "There are {format(n_used / K, digits = 2)} cases per judge on average. Below five, {.fn iv_testjfe} rejects valid instruments too often.",
      i = "Leave out judges with few cases, or pool them."
    ))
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
    white <- function(m) sqrt(n_eff_j) * m
    fit_part <- cbind(1, fit_part)
  } else {
    root <- jfe_whiten(jfe_gram(set), set$w2_j, set$rank)
    white <- function(m) root %*% (n_j * m)
  }
  solve_fit <- function(lhs, rhs) {
    f <- qr(lhs)
    if (f$rank < ncol(lhs)) return(rep(NA_real_, ncol(lhs)))
    as.numeric(qr.coef(f, rhs))
  }
  coef_fit <- solve_fit(white(fit_part), white(mu_j))
  if (anyNA(coef_fit)) {
    cli::cli_abort(c(
      "The judges' treatment propensities do not identify the fit.",
      i = "They hardly differ between judges{if (is.null(x_mat)) '' else ', given {.arg x}'}{if (flexible) '. Lower {.arg basis_order}' else ''}."
    ))
  }

  # Pooled sigma^2 to match n_eff_j: squared residuals from the regression on
  # judge dummies (and x), weighted by w^2, over their expected share of
  # sigma^2. Without weights and x that is the row count less one per judge.
  # Rows with zero weight drop out of both sums.
  ss_over_df <- function(r2) sum(w^2 * r2) / sum(set$df_j)
  slopes <- coef_fit[seq.int(to = length(coef_fit), length.out = ncol(P_j) * basis_order)]
  if (!flexible) {
    u_i <- as.numeric(e_y - e_d %*% slopes)
    sigma2_hat <- ss_over_df(u_i^2)
  } else {
    # See jfe_core.R: the slope of phi at the judge's own propensity.
    slope_j <- as.numeric(outer(p_j, seq_len(basis_order) - 1L, "^") %*%
                            (seq_len(basis_order) * slopes))
    v_i <- as.numeric(e_d)
    u_i <- e_y - slope_j[judge] * v_i
    smooth_j <- function(r2) {
      usable <- set$df_j > 0
      fit <- stats::lm.wfit(cbind(1, powers)[usable, , drop = FALSE],
                            (set$by_judge(w^2 * r2)[, 1L] / set$df_j)[usable],
                            set$df_j[usable])
      as.numeric(cbind(1, powers) %*% ifelse(is.na(fit$coefficients), 0, fit$coefficients))
    }
    # The fitted variance can come close to zero at the ends of the range, so
    # it is held at a tenth of the pooled one or more.
    var_u <- pmax(smooth_j(u_i^2), 0.1 * ss_over_df(u_i^2))
    if (is.null(x_mat)) {
      white <- function(m) sqrt(n_eff_j / var_u) * m
    } else {
      cov_j <- cbind(var_u, smooth_j(u_i * v_i),
                     pmax(smooth_j(v_i^2), 0.1 * ss_over_df(v_i^2)))
      root <- jfe_whiten(jfe_variance(set, slope_j, cov_j), set$w2_j, set$rank)
    }
    coef_fit <- solve_fit(white(fit_part), white(mu_j))
    sigma2_hat <- 1
  }
  alpha_hat <- if (is.null(x_mat)) coef_fit[1L] else 0
  beta_vec <- if (is.null(x_mat)) coef_fit[-1L] else coef_fit
  resid_j <- mu_j - as.numeric(fit_part %*% coef_fit)
  resid_white <- white(resid_j)
  # An outcome with no variation within judges beyond the treatment leaves only
  # rounding error in the residuals and in their variance.
  tiny <- 1e-20 * sum(w * y^2)
  no_noise <- sum(w * u_i^2) <= tiny
  T_n <- if (no_noise) {
    if (sum(n_j * resid_j^2) <= tiny) 0 else Inf
  } else if (is.finite(sigma2_hat) && sigma2_hat > 0) {
    sum(resid_white^2) / sigma2_hat
  } else {
    NA_real_
  }
  p_value_asy <- if (!is.na(T_n)) {
    stats::pchisq(T_n, df = df_test, lower.tail = FALSE)
  } else {
    NA_real_
  }

  # A single slope, for the pairwise diagnostics below, exists only for a
  # binary treatment and a linear fit.
  beta_hat <- if (M == 1L && !flexible) beta_vec else NA_real_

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
  lhs <- white(fit_part)
  rhs <- white(mu_j)
  one_boot <- function() {
    Wv <- if (gaussian_mult) {
      stats::rnorm(n)
    } else {
      sample(c(-1, 1), n, replace = TRUE)
    }
    mu_star <- set$moments(Wv * e_y) / n_j
    if (!flexible) {
      fit_star <- set$moments(Wv * e_d) / n_j
    } else {
      # Delta method again: d(p^k) = k p^(k - 1) dp.
      dp <- set$means(Wv * e_d)
      if (!is.null(set$x_load)) {
        dp <- dp - set$x_load %*% crossprod(set$qx, sqrt(w) * Wv * e_d)
      }
      d_powers <- sweep(outer(p_j, seq_len(basis_order) - 1L, "^"), 2L,
                        seq_len(basis_order), "*") * as.numeric(dp)
      fit_star <- if (is.null(x_mat)) d_powers else
        d_powers - set$b %*% crossprod(set$b, d_powers) / n_j
    }
    if (is.null(x_mat)) fit_star <- cbind(0, fit_star)
    lhs_b <- lhs + white(fit_star)
    rhs_b <- rhs + white(mu_star)
    coef_b <- solve_fit(lhs_b, rhs_b)
    if (anyNA(coef_b)) return(NA_real_)
    resid_b <- rhs_b - lhs_b %*% coef_b - resid_white
    if (no_noise) {
      0
    } else if (is.finite(sigma2_hat) && sigma2_hat > 0) {
      sum(resid_b^2) / sigma2_hat
    } else {
      NA_real_
    }
  }
  boot_stats <- par_boot(n_boot, one_boot, parallel)

  p_value_boot <- if (length(boot_stats) > 0L && !is.na(T_n)) {
    mean(boot_stats >= T_n, na.rm = TRUE)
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
    late_dev <- pairwise_late - beta_hat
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
      coef = if (M == 1L && basis_order == 1L) {
               c(intercept = alpha_hat, slope = beta_hat)
             } else if (M == 1L) {
               c(intercept = alpha_hat,
                 stats::setNames(beta_vec, paste0("delta_p", seq_len(basis_order))))
             } else {
               c(intercept = alpha_hat,
                 stats::setNames(beta_vec, paste0("beta_d", d_labels[-1L])))
             },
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
