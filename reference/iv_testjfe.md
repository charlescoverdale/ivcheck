# Frandsen-Lefgren-Leslie (2023) test for instrument validity in judge-fixed-effects designs

Jointly tests the local exclusion and monotonicity assumptions when the
instruments are a set of mutually exclusive dummy variables (the
leniency-of-assigned-judge design). Supports binary and multivalued
discrete treatments. Under exclusion and monotonicity, the per-judge
mean outcome `mu_j = E[Y | J = j]` is a function of the per-judge
treatment propensities. The default test (`basis_order = 1`) also
requires that function to be linear in `P(D = d | J = j)`, which holds
when compliers' mean gains do not depend on which judges move them (no
sorting on gains). A rejection is evidence against exclusion,
monotonicity, or that homogeneity.

## Usage

``` r
iv_testjfe(object, ...)

# Default S3 method
iv_testjfe(
  object,
  d,
  z,
  x = NULL,
  n_boot = 1000,
  alpha = 0.05,
  method = c("asymptotic", "bootstrap"),
  weights = NULL,
  basis_order = 1L,
  parallel = TRUE,
  ...
)

# S3 method for class 'fixest'
iv_testjfe(
  object,
  x = NULL,
  n_boot = 1000,
  alpha = 0.05,
  method = c("asymptotic", "bootstrap"),
  weights = NULL,
  basis_order = 1L,
  parallel = TRUE,
  ...
)

# S3 method for class 'ivreg'
iv_testjfe(
  object,
  x = NULL,
  n_boot = 1000,
  alpha = 0.05,
  method = c("asymptotic", "bootstrap"),
  weights = NULL,
  basis_order = 1L,
  parallel = TRUE,
  ...
)
```

## Arguments

- object:

  For the default method: a numeric outcome vector. For the `fixest` and
  `ivreg` methods: a fitted instrumental variable model from
  [fixest::feols](https://lrberge.github.io/fixest/reference/feols.html)
  or
  [`ivreg::ivreg()`](https://zeileis.github.io/ivreg/reference/ivreg.html).

- ...:

  Further arguments passed to methods. The default method warns about
  arguments it does not have.

- d:

  Treatment vector (default method only): binary 0/1, or multivalued
  (numeric or factor, up to 20 levels).

- z:

  Factor, character or numeric vector that identifies the judge (or
  other random-assignment unit), or a matrix of mutually exclusive dummy
  variables.

- x:

  Optional numeric vector, matrix, or data frame of covariates, such as
  court dummies. If supplied, `y`, `d` and the judge dummies are all
  residualised on `x`. Judge contrasts that `x` absorbs drop out of the
  statistic and of the degrees of freedom.

- n_boot:

  Number of bootstrap replications. Default 1000. Use more, such as
  5000, to report a p-value to three decimal places. With 0, only the
  statistic is computed.

- alpha:

  Significance level for the returned verdict. Default 0.05.

- method:

  Reference distribution for the p-value. `"asymptotic"` (default) uses
  the chi-squared with `K - (basis_order + 1)` degrees of freedom (fewer
  if `x` absorbs judge contrasts). `"bootstrap"` uses the multiplier
  bootstrap of the restricted-model residual process. Asymptotic is fast
  and accurate for moderate `K`; bootstrap is preferred for small `K` or
  if errors are far from normal.

- weights:

  Optional sampling (survey) weights: a non-negative numeric vector of
  length equal to the sample size. Per-judge means of the outcome and
  the treatment are weighted means. Each judge's precision in the fit
  and in the statistic is its Kish effective sample size
  `sum(w)^2 / sum(w^2)`, and the residual variance is pooled with
  weights `w^2`, so the chi-squared reference holds under survey
  weights. Under precision weights (error variance proportional to
  `1 / w`) it holds as judge samples grow, but can over-reject mildly
  when the weights are very uneven. The bootstrap perturbs each row in
  proportion to its weight, with Gaussian multipliers when the positive
  weights vary (Rademacher otherwise). Rows with zero weight drop out.
  Equal weights give the unweighted test.

- basis_order:

  Order of the polynomial basis used to approximate the outcome /
  propensity function `phi(p)`, as in the first step of the
  semiparametric test in the online appendix of Frandsen, Lefgren and
  Leslie (2023). Default `1L` reduces to the Sargan-Hansen
  overidentification form, which imposes constant treatment effects.
  Values above 1 relax this to
  `phi(p) = delta_0 + delta_1 p + delta_2 p^2 + ... + delta_m p^m` and
  test the joint-zero restriction on judge residuals under the richer
  fit. The variance of those residuals uses the slope of `phi` at each
  judge's own propensity and may differ between judges (see Details).
  Only binary treatment is supported when `basis_order > 1`. The
  slope-bounded moment-inequality component of the FLL test is not
  implemented.

- parallel:

  Logical. Spread the work over several cores on POSIX systems via
  [parallel::mclapply](https://rdrr.io/r/parallel/mclapply.html) where
  that helps. Default `TRUE`.
  [`set.seed()`](https://rdrr.io/r/base/Random.html) makes p-values
  reproducible either way.

## Value

An object of class `iv_test`; see
[iv_kitagawa](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
for element descriptions. Additional elements:

- n_judges:

  Number of distinct judges / assignment groups.

- coef:

  Fitted weighted-LS slope and intercept of `mu_j` on `p_j`. With `x`,
  the intercept has been taken out and is reported as 0.

- pairwise_late:

  `K x K` matrix of pairwise Wald LATE estimates
  `(mu_j - mu_k) / (p_j - p_k)`. Under the null with constant complier
  effects every entry estimates the same LATE.

- worst_pair:

  List identifying the judge pair with the largest deviation of its Wald
  LATE from the fitted slope; useful for diagnosing the source of a
  rejection.

## Details

Under the joint null with constant complier effects, each pair of judges
`(j, k)` identifies the same LATE via the Wald estimator
`(mu_j - mu_k) / (p_j - p_k)`. The main test in Frandsen, Lefgren and
Leslie (2023) is nonparametric. Their online appendix adds a
semiparametric one, which fits a curve to the judges' means and bounds
its slope. The default test here is the special case of that fit in
which the curve is a line, without the bound: the Sargan-Hansen
overidentification test of "all pairwise LATEs equal". Without constant
effects, exclusion and monotonicity imply only that `mu_j` is a function
of `p_j`; `basis_order > 1` relaxes the linearity. Under binary
treatment with WLS weighting, that overidentification test is
algebraically the weighted sum of squared residuals from the linear fit
`mu_j = alpha + beta * p_j`, divided by a pooled variance estimator.
`iv_testjfe` computes this quadratic form and, by default, compares to a
chi-squared distribution with `K - 2` degrees of freedom. The multiplier
bootstrap of the restricted residual process is available via
`method = "bootstrap"` for small-K robustness.

**Covariates.** With `x` and equal weights, the default test is the
Sargan test of two-stage least squares with the judge dummies as
instruments and `x` as controls, except that the residual variance is
the one within judges. With court dummies in `x`, judges are compared
within courts only: 40 judges in 10 courts leave 29 degrees of freedom,
not 38. `binding` and `pairwise_late` then refer to outcomes and
treatment net of `x`. A model with fixed effects stops with an error:
pass them as dummies in `x`. Cases are treated as independent, also when
the fitted model has clustered standard errors.

**`basis_order` above 1.** The fitted value for a judge is `phi` at an
estimated propensity. By the delta method (Frandsen, Lefgren and Leslie
2023, online appendix, Theorem 4), the noise in a judge's residual is
that of the mean of `y - phi'(p_j) d`, with the slope at the judge's own
propensity. Its variance differs between judges. Under the null it
depends on the judge only through the propensity, so it is fitted as a
polynomial in `p_j` of order `basis_order`, and the fit is repeated with
those variances as weights. The derivation, also for `x`, is in comments
at the top of `R/jfe_core.R` in the package source.

**Note on finite-sample size.** Per-judge propensities `p_j` enter the
test as estimated regressors. At modest per-judge sample sizes (`n_j`
below a few hundred), finite-sample binomial noise in `hat p_j`
compresses the distribution of the test statistic below the asymptotic
chi-squared reference, producing a test that is mildly conservative at
nominal 5 percent. Empirical size at `K = 20`, `N = 3000` is 3.9 percent
under the asymptotic method and 4.3 percent under the bootstrap. In 14
designs with `x`, most with 40 judges of 50 cases each, the asymptotic
method rejected 3.8 to 6.5 percent of the time (1,000 samples, Monte
Carlo standard error 0.7). The bootstrap rejected 5.0 to 7.0 percent in
four designs of that size, so it is no safer when judges have few cases.
`basis_order = 2` rejected 3.6 to 6.3 percent of the time in most
designs (1,000 samples). It rejected 9.8 percent with 50 cases per
judge, and 7.8 percent with 200, where the outcome has little noise of
its own and gains vary strongly with the propensity.

With fewer than five cases per judge the test rejects too often, and it
gives a warning: 14 percent of the time with 100 judges of two cases,
and 10 percent with three (500 samples). Leave out judges with few
cases, or pool them. If no judge has a second case the test stops.

The returned object includes `pairwise_late`, the `K x K` matrix of
pairwise Wald LATE estimates, and `worst_pair`, the judge pair with the
largest absolute deviation from the fitted slope. A pair whose Wald LATE
deviates far from the common slope is the first place to look when
investigating a rejection.

**Multivalued treatment.** For `D` with `M + 1` distinct values
(`0, 1, ..., M`), the fit becomes a multiple WLS regression of `mu_j` on
the `M`-vector `(P(D = 1 | J), ..., P(D = M | J))` and the statistic is
compared to `chi^2_{K - M - 1}`. This is a direct generalisation of the
binary statistic; no published proof covers it. Under exclusion and
Angrist-Imbens monotonicity, `mu_j` is `E[Y(0)]` plus a sum of one
function per margin, each a function of `P(D >= m | J = j)` alone. The
linear fit also requires that, on each margin from `m - 1` to `m`,
compliers have the same mean gain whichever pair of judges moves them.
Gains may differ across margins, and judges may shift different margins.
Sorting on gains along any margin makes the test reject a valid design
with probability tending to one as judge samples grow, as for binary `D`
at `basis_order = 1`; `basis_order > 1` is not yet available to relax
this for multivalued `D`. The test also has no power against judges that
are ordered differently on different margins (more lenient on `0 -> 1`
but stricter on `1 -> 2`) when margin effects are constant, although
that violates monotonicity. `pairwise_late` and `worst_pair` are only
defined for binary `D` and return `NULL` otherwise.

## References

Frandsen, B. R., Lefgren, L. J., and Leslie, E. C. (2023). Judging Judge
Fixed Effects. *American Economic Review*, 113(1), 253-277.
[doi:10.1257/aer.20201860](https://doi.org/10.1257/aer.20201860)

Imbens, G. W. and Angrist, J. D. (1994). Identification and Estimation
of Local Average Treatment Effects. *Econometrica*, 62(2), 467-475.
[doi:10.2307/2951620](https://doi.org/10.2307/2951620)

## See also

[`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
for the unconditional binary-treatment test,
[`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
for the conditional version with covariates, and
[`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md)
for a one-shot wrapper that runs all applicable tests.

Other iv_tests:
[`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md),
[`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)

## Examples

``` r
# \donttest{
set.seed(1)
n <- 2000
judge <- sample.int(20, n, replace = TRUE)
d <- rbinom(n, 1, 0.3 + 0.02 * judge)
y <- rnorm(n, mean = d)
iv_testjfe(y, d, judge, n_boot = 200, parallel = FALSE)
#> 
#> ── Frandsen-Lefgren-Leslie (2023) ──────────────────────────────────────────────
#> Sample size: 2000
#> Statistic: 27.2, p-value: 0.0751
#> Verdict: cannot reject IV validity at 0.05
# }
```
