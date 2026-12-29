# Frandsen-Lefgren-Leslie (2023) test for instrument validity in judge-fixed-effects designs

Jointly tests the local exclusion and monotonicity assumptions when the
instruments are a set of mutually exclusive dummy variables (the
leniency-of-assigned-judge design). Supports binary and multivalued
discrete treatments. Under exclusion and monotonicity, the per-judge
mean outcome `mu_j = E[Y | J = j]` is a function of the per-judge
treatment propensities. The default test (`basis_order = 1`) also
requires that function to be linear in `P(D = d | J = j)`, which holds
when compliers' mean gains do not depend on which judges move them (no
sorting on gains). So a rejection is evidence against exclusion, against
monotonicity, or against equal gains. It does not by itself show that
the instrument is invalid.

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

  Where the p-value comes from. `"asymptotic"` (default) uses a formula,
  and `"bootstrap"` simulates the noise in the judges' means from the
  residuals. Both allow the variance of the outcome to differ between
  judges (see "Unequal variances"). They give nearly the same answer,
  and the formula is much faster.

- weights:

  Optional sampling (survey) weights: a non-negative numeric vector of
  length equal to the sample size. Per-judge means of the outcome and
  the treatment are weighted means. Each judge's precision in the fit
  and in the statistic is its Kish effective sample size
  `sum(w)^2 / sum(w^2)`. The reference distribution adds up the squared
  contributions of the cases, weights included, so it holds for survey
  weights and for precision weights. The bootstrap perturbs each row in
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
  fit. Only binary treatment is supported when `basis_order > 1`. The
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

- df:

  The two degrees of freedom of the reference distribution (see "Unequal
  variances").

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
treatment with WLS weighting, that overidentification statistic is
algebraically the weighted sum of squared residuals from the linear fit
`mu_j = alpha + beta * p_j`, divided by a pooled variance estimator.
That is the `statistic` that `iv_testjfe` returns. It is close to the
Sargan statistic that `fixest::fitstat(m, "sargan")` and
[`summary()`](https://rdrr.io/r/base/summary.html) of an `ivreg` model
print, which divide by a slightly different variance.

**Unequal variances.** The Sargan test compares that statistic with a
chi-squared distribution. This is right only if the outcome varies as
much for one judge as for another. It does not if courts differ in how
common the outcome is, or if the treatment helps some people more than
others. The p-value here uses the variance of each judge's own cases
instead. The statistic is then a weighted sum of chi-squared variables,
and an F distribution with the same mean and variance takes its place,
as in Box (1954). `df` has its two degrees of freedom. If the variances
are equal and judges have many cases, this is the Sargan test: `df[1]`
is close to `K - 2`. The derivation is in comments at `jfe_reference()`
in `R/jfe_core.R` in the package source.

**Covariates.** With `x` and equal weights, the statistic is that of the
Sargan test of two-stage least squares with the judge dummies as
instruments and `x` as controls, except that the residual variance is
the one within judges. With court dummies in `x`, judges are compared
within courts only: 40 judges in 10 courts leave at most 29 degrees of
freedom, not 38. `binding` and `pairwise_late` then refer to outcomes
and treatment net of `x`. A model with fixed effects stops with an
error: pass them as dummies in `x`. Cases are treated as independent,
also when the fitted model has clustered standard errors.

**`basis_order` above 1.** The fitted value for a judge is `phi` at an
estimated propensity. By the delta method (Frandsen, Lefgren and Leslie
2023, online appendix, Theorem 4), the noise in a judge's residual is
that of the mean of `y - phi'(p_j) d`, with the slope at the judge's own
propensity. The derivation, also for `x`, is in comments at the top of
`R/jfe_core.R`.

**How often it rejects a valid instrument.** In simulations at the 5
percent level, 5.7 percent of the time at most in 18 designs with
unequal variances or few cases per judge (2,000 samples each). The
Sargan test rejected up to 78 percent there: that was with large courts
where the outcome varies little and small ones where it varies a lot. In
17 designs with covariates, survey weights or three treatment values the
most was 6.3 percent (1,000 samples each). With `basis_order = 2` most
of 26 designs were between 3 and 6 percent, but where gains vary
strongly with the propensity and the outcome has little noise of its own
it reached 7 percent with 200 cases per judge and 9.5 percent with 50.
The bootstrap gives nearly the same p-values and is no safer.

The test is cautious if judges have few cases or the outcome is very
skewed. With two cases per judge it rejects a valid instrument 0.7
percent of the time and misses most violations. Below five cases per
judge it gives a warning: leave out judges with few cases, or pool them.
If no judge has a second case the test stops.

The returned object includes `pairwise_late`, the `K x K` matrix of
pairwise Wald LATE estimates, and `worst_pair`, the judge pair with the
largest absolute deviation from the fitted slope. A pair whose Wald LATE
deviates far from the common slope is the first place to look when
investigating a rejection.

**Multivalued treatment.** For `D` with `M + 1` distinct values
(`0, 1, ..., M`), the fit becomes a multiple WLS regression of `mu_j` on
the `M`-vector `(P(D = 1 | J), ..., P(D = M | J))` and the reference has
at most `K - M - 1` degrees of freedom. This is a direct generalisation
of the binary statistic; no published proof covers it. Under exclusion
and Angrist-Imbens monotonicity, `mu_j` is `E[Y(0)]` plus a sum of one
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

Box, G. E. P. (1954). Some Theorems on Quadratic Forms Applied in the
Study of Analysis of Variance Problems, I. Effect of Inequality of
Variance in the One-Way Classification. *The Annals of Mathematical
Statistics*, 25(2), 290-302.
[doi:10.1214/aoms/1177728786](https://doi.org/10.1214/aoms/1177728786)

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
#> Statistic: 27.2, p-value: 0.0794
#> Verdict: cannot reject IV validity at 0.05
# }
```
