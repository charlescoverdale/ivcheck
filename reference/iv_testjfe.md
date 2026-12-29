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
  statistic and of the degrees of freedom. With a fitted model the
  default is the model's own controls, and an `x` given here takes their
  place.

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
  contributions of the cases, weights included. If weights depend on the
  outcome and a few cases carry most of a judge's weight, the test can
  still reject a valid instrument too often. The bootstrap perturbs each
  row in proportion to its weight, with Gaussian multipliers when the
  positive weights vary (Rademacher otherwise). Rows with zero weight
  drop out. Equal weights give the unweighted test.

- basis_order:

  Order of the polynomial basis used to approximate the outcome /
  propensity function `phi(p)`, as in the first step of the
  semiparametric test in the online appendix of Frandsen, Lefgren and
  Leslie (2023). Default `1L` fits a line, which imposes constant
  treatment effects. Values above 1 relax this to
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
  variances"). `statistic / df[1]` is compared with an F distribution,
  which gives `p_value_asymptotic`.

- p_values:

  The p-value with each judge's own variance and the one with a single
  variance for all (see "Unequal variances"). The larger is
  `p_value_asymptotic`, and `statistic`, `df` and `test_slope` belong to
  it.

- first_stage:

  F statistic for whether treatment differs between judges, allowing for
  unequal variances. With several treatment levels or `basis_order`
  above 1, it is for the combination that differs least.

- n_judges:

  Number of distinct judges / assignment groups.

- coef:

  Weighted least squares intercept and slope of `mu_j` on `p_j`. With
  `x`, the intercept has been taken out and is reported as 0.

- test_slope:

  The slope with the largest p-value, at which the statistic is taken
  (see "The slope"). It is not an estimate of the effect of the
  treatment: with a large violation, or if judges differ little, it can
  be anything, even infinite.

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
`iv_testjfe` starts from that sum, and differs in the slope and in what
the sum is compared with.

**The slope.** The judges' means should lie on a line, but its slope is
not known. `iv_testjfe` works out a p-value for every slope and reports
the largest, so it rejects only if no slope fits. If the instrument is
valid, the p-value at the true slope is below 0.05 in about 5 percent of
samples, and the largest cannot be below that one. So the test rejects a
valid instrument no more often than it should, as far as the
approximation under "Unequal variances" holds, however little judges
differ. At a given slope and with equal variances the statistic is that
of Anderson and Rubin (1949).

`fixest::fitstat(m, "sargan")` and
[`summary()`](https://rdrr.io/r/base/summary.html) of an `ivreg` model
print the Sargan statistic at the slope of two-stage least squares. That
slope treats the judges' propensities as known, although they are
estimated too. If judges differ little from each other, and treated
people would have had other outcomes than untreated ones anyway, the
slope is pulled away from the effect of the treatment. The judges' means
then look too far from the line, and the Sargan test rejects valid
instruments. Trying every slope avoids that at the price of a degree of
freedom, `K - 1` where the Sargan test has `K - 2`. With 20 judges that
costs little power, with three to five more: in large samples, where a
test with `K - 2` would find a violation 80 percent of the time, this
one finds it 76 percent of the time with 20 judges, 71 with five and 64
with three.

`coef` has the slope of two-stage least squares and `test_slope` the one
with the largest p-value. If the instrument is valid and judges differ
clearly, the two are nearly the same. `binding` and `worst_pair` are
measured from the line of `coef`.

**Judges that differ too little.** The test then has nothing to go by:
some slope fits almost any violation. `first_stage` measures how much
they differ. There is a warning if chance alone would give judges who
differ as much in more than 1 in 10,000 samples. That is an F below
about 2 with 40 judges, 3 with 20, 6 with five and 9 with three. In
simulations with 20 or 40 judges, and random direct effects that it
finds at least 86 percent of the time if judges differ clearly, it found
them 10 to 14 percent of the time with an F of 1.2, 41 to 70 percent
with 1.7 to 1.8, and 79 to 96 percent with 2.7 to 2.9. With five judges
it found effects of that size at most 36 percent of the time however
much the judges differ, and with three at most 17.

**Unequal variances.** The Sargan test compares that statistic with a
chi-squared distribution. This is right only if the outcome varies as
much for one judge as for another. It does not if courts differ in how
common the outcome is, or if the treatment helps some people more than
others. The first p-value here uses the variance of each judge's own
cases instead. The statistic is then a weighted sum of chi-squared
variables, and an F distribution with the same mean and variance takes
its place, as in Box (1954).

A judge's own variance can be far too small by chance. If 2 percent of
people have the outcome, two judges with 20 cases in three see none of
it, and their means look exact. So there is a second p-value, with one
variance for all judges, and the larger of the two is reported. The
price is power if the outcome really varies much less for the judges who
break the rule. In simulations with one judge of 2,000 cases and eight
of 100 who broke it, the test nearly always found this if outcomes
varied equally, 61 percent of the time if they varied twice as much for
the big judge, and hardly ever at three times as much. The first p-value
alone found it nearly every time. There is a warning if only the first
is below `alpha`.

`df` has the two degrees of freedom of the p-value reported. If the
variances are equal and judges have many cases, `df[1]` is close to
`K - 1`. The derivation is in comments at `jfe_terms()` in
`R/jfe_core.R` in the package source.

**Covariates.** With `x`, the sum of squares is that of a Sargan test
with the judge dummies as instruments and `x` as controls, except for
the slope. With court dummies in `x`, judges are compared within courts
only: 40 judges in 10 courts leave at most 30 degrees of freedom, not
39. `binding` and `pairwise_late` then refer to outcomes and treatment
net of `x`. A model with fixed effects stops with an error: pass them as
dummies in `x`. Cases are treated as independent, also when the fitted
model has clustered standard errors.

**`basis_order` above 1.** The fitted value for a judge is `phi` at an
estimated propensity. By the delta method (Frandsen, Lefgren and Leslie
2023, online appendix, Theorem 4), the noise in a judge's residual is
that of the mean of `y - phi'(p_j) d`, with the slope at the judge's own
propensity. The derivation, also for `x`, is in comments at the top of
`R/jfe_core.R`.

**How often it rejects a valid instrument.** In simulations at the 5
percent level, 5.7 percent of the time at most in 40 designs with
unequal variances, few cases per judge or judges that differ little
(2,000 samples each). The Sargan test rejected 26 percent of the time
with 100 judges of 50 cases who treat 40 to 60 percent of people, 77
percent with large courts where the outcome varies little and small ones
where it varies a lot, and 99.9 percent where both come together. In 23
other designs, most of them with covariates, survey weights or three
treatment values, `iv_testjfe` rejected at most 5.1 percent of the time
(1,000 samples each), and in 31 designs with `basis_order = 2` at most
3.7 percent. The bootstrap gives nearly the same p-values and is no
safer.

**Judges with few cases.** If all judges have few cases, or the outcome
is rare or very skewed, the test is cautious: with two cases per judge
it hardly ever rejects. If a few judges have few cases, it can reject a
valid instrument too often when the outcome varies much more for them
than for the others. Beside 19 judges with 200 cases, one with five
times the spread led to 17 percent with two cases, 9 percent with five
and 7 percent with ten. There is a warning if any judge has fewer than
ten. With survey weights that is the effective number,
`sum(w)^2 / sum(w^2)`, so a judge whose weight lies in a few cases
counts as small. Leave those judges out, or pool them. If no judge has a
second case the test stops.

The returned object includes `pairwise_late`, the `K x K` matrix of
pairwise Wald LATE estimates, and `worst_pair`, the judge pair with the
largest absolute deviation from the fitted slope. A pair whose Wald LATE
deviates far from the common slope is the first place to look when
investigating a rejection.

**Multivalued treatment.** For `D` with `M + 1` distinct values
(`0, 1, ..., M`), the fit becomes a multiple WLS regression of `mu_j` on
the `M`-vector `(P(D = 1 | J), ..., P(D = M | J))` and the p-value is
the largest over the `M` slopes. This is a direct generalisation of the
binary test. Under exclusion and Angrist-Imbens monotonicity, `mu_j` is
`E[Y(0)]` plus a sum of one function per margin, each a function of
`P(D >= m | J = j)` alone. The linear fit also requires that, on each
margin from `m - 1` to `m`, compliers have the same mean gain whichever
pair of judges moves them. Gains may differ across margins, and judges
may shift different margins. Sorting on gains along any margin makes the
test reject a valid design with probability tending to one as judge
samples grow, as for binary `D` at `basis_order = 1`; `basis_order > 1`
is not yet available to relax this for multivalued `D`. The test also
has no power against judges that are ordered differently on different
margins (more lenient on `0 -> 1` but stricter on `1 -> 2`) when margin
effects are constant, although that violates monotonicity.
`pairwise_late` and `worst_pair` are only defined for binary `D` and
return `NULL` otherwise.

## References

Frandsen, B. R., Lefgren, L. J., and Leslie, E. C. (2023). Judging Judge
Fixed Effects. *American Economic Review*, 113(1), 253-277.
[doi:10.1257/aer.20201860](https://doi.org/10.1257/aer.20201860)

Anderson, T. W. and Rubin, H. (1949). Estimation of the Parameters of a
Single Equation in a Complete System of Stochastic Equations. *The
Annals of Mathematical Statistics*, 20(1), 46-63.
[doi:10.1214/aoms/1177730090](https://doi.org/10.1214/aoms/1177730090)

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
#> Statistic: 27, p-value: 0.105
#> Verdict: cannot reject IV validity at 0.05
# }
```
