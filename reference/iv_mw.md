# Mourifie-Wan (2017) test for instrument validity

Tests the inequalities of Kitagawa (2015) and Mourifie and Wan (2017)
for instrument validity. Without covariates `x`, `iv_mw` runs the
variance-weighted test of
[`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md),
not Mourifie and Wan's own. With a covariate, the inequalities must hold
at every value of `x`. `iv_mw` then compares rows with similar `x` and
different values of the instrument, and looks for the largest violation
over intervals of the outcome and ranges of `x`.

## Usage

``` r
iv_mw(object, ...)

# Default S3 method
iv_mw(
  object,
  d,
  z,
  x = NULL,
  basis_order = NULL,
  x_grid_size = NULL,
  y_grid_size = 50L,
  adaptive = TRUE,
  grid = NULL,
  n_boot = 1000,
  alpha = 0.05,
  weights = NULL,
  parallel = TRUE,
  ...
)

# S3 method for class 'fixest'
iv_mw(
  object,
  x = NULL,
  basis_order = NULL,
  x_grid_size = NULL,
  y_grid_size = 50L,
  adaptive = TRUE,
  grid = NULL,
  n_boot = 1000,
  alpha = 0.05,
  weights = NULL,
  parallel = TRUE,
  ...
)

# S3 method for class 'ivreg'
iv_mw(
  object,
  x = NULL,
  basis_order = NULL,
  x_grid_size = NULL,
  y_grid_size = 50L,
  adaptive = TRUE,
  grid = NULL,
  n_boot = 1000,
  alpha = 0.05,
  weights = NULL,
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

  Binary 0/1 treatment vector (default method only).

- z:

  Discrete instrument: numeric, logical, character or factor (default
  method only). Cut a continuous instrument into four or five bands
  first.

- x:

  Optional covariate: a numeric vector, or a matrix or data frame with
  one column. More than one column stops with an error (see "Several
  covariates" below). If `NULL`, the test is unconditional.

- basis_order, x_grid_size, grid:

  No longer used, and ignored with a warning. They set up the
  regressions that the test used up to version 0.1.3.

- y_grid_size:

  Number of cut points of the outcome between which intervals are
  formed. Default 50. All distinct values are used if there are no more
  than this.

- adaptive:

  Logical. If `TRUE` (default), the critical values leave out
  inequalities that are clearly slack: those whose observed value is
  below `-kappa_n`, with `kappa_n = sqrt(log(log(n)))`, in the style of
  Andrews and Soares (2010). If `FALSE`, they use all of them.

- n_boot:

  Number of bootstrap replications. Default 1000. Use more, such as
  5000, to report a p-value to three decimal places. With 0, only the
  statistic is computed. A p-value of 0 means that no draw was as large,
  so it is below `1 / n_boot`.

- alpha:

  Significance level for the returned verdict. Default 0.05.

- weights:

  Optional survey weights, as in
  [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md).
  Used only without `x`. With `x` they are ignored, with a warning.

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

- conditional:

  Logical, whether covariates were supplied.

- kappa_n:

  Andrews-Soares tuning parameter used (`NA` if not applicable).

With `x`, `binding` describes the largest violation: the instrument
values, the treatment status, the range of `x` from `x_lower` to
`x_upper`, and the outcome interval `(y_lower, y_upper]` at `x`, the
middle of that range. The interval moves with `x`, as explained below.
`y` repeats `y_upper`.

## Details

**How it works with `x`.** Rows are sorted by `x` and put into groups of
at least five neighbours, with rows that have the same `x` kept
together. Within each group, the test compares how often an outcome in
some interval occurs with each value of the instrument. It adds these
differences up over ranges of `x`: all of it, then overlapping halves,
quarters and eighths. The statistic is the largest violation, over
ranges of `x` and intervals of the outcome, divided by its standard
error. As in
[`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md),
the standard error has a floor: that of an indicator with standard
deviation 0.15.

The intervals follow the outcome as it moves with `x`. They are measured
from a smoothing spline of the outcome on `x`, fitted for each treatment
status without using the instrument. A poor fit costs power, but does
not make the test reject a valid instrument. If the outcome has three
values or fewer, the intervals stay where they are.

**Critical values** come from shuffling the instrument among the rows of
each group, with outcome, treatment and `x` held fixed. On the boundary
of the null, outcome and treatment are independent of the instrument
given `x`. If the rows of a group share the same `x`, the shuffled
statistic then has exactly the distribution of the observed one, in
samples of any size, with `adaptive = FALSE`. By default the data decide
which inequalities are left out, and with a continuous `x` neighbours
differ a little, so in both cases it holds approximately.

**This is not the procedure of the paper.** Mourifie and Wan write the
same inequalities as moments given the outcome and the covariates,
estimate those, and use the intersection bounds of Chernozhukov, Lee,
and Rosen (2013). Averaging the inequalities over ranges of `x` follows
Andrews and Shi (2013), and comparing within groups is the idea of
Cochran (1954) and of Mantel and Haenszel (1959). The derivation is in
comments in `R/mw_core.R` in the package source, with the treatment of
more than two instrument values and of the direction of the first stage,
which follow
[`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md).

**Size with `x`.** In 137 simulated designs with a valid instrument and
200 to 2,000 observations, the 5% test rejected at most 4.6% of the time
(500 samples each, so give or take 1 point). The designs have 5% to 50%
of the sample at `z = 1`, outcomes that jump or cycle with `x`, and
instruments that `x` almost determines. In 98 of them it rejected less
than 1% of the time. The test is cautious when the instrument does not
move the treatment, because the first stage could then go either way and
it needs evidence against both, and when no inequality is close to
binding. The scripts are in `data-raw/size-study` in the package source.

**Power with `x`.** Conditioning on a covariate that does not matter
costs power. In one design with a real violation, 1,000 observations and
half of them at `z = 1`, the test rejected 60% of the time given such a
covariate, and
[`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
rejected 84% of the time without it. The cost is larger when the
instrument is uneven: with a fifth of the observations at `z = 1`, the
figures were 12% and 65%. Even given a covariate that explains the
outcome they were 37% and 68%, against 87% and 82% at a half.

**What it assumes about `x`.** The outcome, and the chance of each
instrument value, should change smoothly with `x`, because neighbours
are compared. The instrument should also move the treatment in the same
direction at every `x`. If it raises it for some values and lowers it
for others, the test rejects. If `x` is a fitted probability, that model
has to be right: a wrong one can lead to rejections of a valid
instrument. So can a sample that was drawn by the outcome.

**Several covariates.** For a binary instrument, condition on the
probability of the instrument given all of them, for example the fitted
values of `glm(z ~ x1 + x2, family = binomial)`. Given that probability,
the covariates have the same distribution in both instrument cells
(Rosenbaum and Rubin 1983). So if the inequalities hold given the
covariates, they hold given the probability. An index that predicts the
treatment does not have this property.

**Fixed effects.** A model with fixed effects stops with an error,
because the test needs the values of the instrument and subtracting
group means destroys them. If every group has at least five rows, pass
the number of the group as `x`. Rows are then compared only within their
own group, whatever the numbering. With smaller groups, rows of
neighbouring numbers are put together although they have nothing in
common, and the test can reject a valid instrument: 42% of the time in
simulations with 150 groups of four rows. It warns if `x` looks like the
number of such groups, or like a covariate that is measured once for
each of them.

**Clustering.** Rows are treated as independent, also when the fitted
model has clustered standard errors.

## References

Mourifie, I. and Wan, Y. (2017). Testing Local Average Treatment Effect
Assumptions. *Review of Economics and Statistics*, 99(2), 305-313.
[doi:10.1162/REST_a_00622](https://doi.org/10.1162/REST_a_00622)

Chernozhukov, V., Lee, S., and Rosen, A. M. (2013). Intersection Bounds:
Estimation and Inference. *Econometrica*, 81(2), 667-737.
[doi:10.3982/ECTA8718](https://doi.org/10.3982/ECTA8718)

Andrews, D. W. K. and Soares, G. (2010). Inference for Parameters
Defined by Moment Inequalities Using Generalized Moment Selection.
*Econometrica*, 78(1), 119-157.
[doi:10.3982/ECTA7502](https://doi.org/10.3982/ECTA7502)

Andrews, D. W. K. and Shi, X. (2013). Inference Based on Conditional
Moment Inequalities. *Econometrica*, 81(2), 609-666.
[doi:10.3982/ECTA9370](https://doi.org/10.3982/ECTA9370)

Cochran, W. G. (1954). Some Methods for Strengthening the Common
Chi-Squared Tests. *Biometrics*, 10(4), 417-451.
[doi:10.2307/3001616](https://doi.org/10.2307/3001616)

Mantel, N. and Haenszel, W. (1959). Statistical Aspects of the Analysis
of Data from Retrospective Studies of Disease. *Journal of the National
Cancer Institute*, 22(4), 719-748.
[doi:10.1093/jnci/22.4.719](https://doi.org/10.1093/jnci/22.4.719)

Rosenbaum, P. R. and Rubin, D. B. (1983). The Central Role of the
Propensity Score in Observational Studies for Causal Effects.
*Biometrika*, 70(1), 41-55.
[doi:10.1093/biomet/70.1.41](https://doi.org/10.1093/biomet/70.1.41)

Imbens, G. W. and Angrist, J. D. (1994). Identification and Estimation
of Local Average Treatment Effects. *Econometrica*, 62(2), 467-475.
[doi:10.2307/2951620](https://doi.org/10.2307/2951620)

## See also

[`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
for the unconditional case, and
[`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md),
which picks the test for a fitted model.

Other iv_tests:
[`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)

## Examples

``` r
# \donttest{
set.seed(1)
n <- 500
z <- sample(0:1, n, replace = TRUE)
d <- rbinom(n, 1, 0.3 + 0.4 * z)
y <- rnorm(n, mean = d)
iv_mw(y, d, z, n_boot = 200, parallel = FALSE)
#> 
#> ── Kitagawa (2015) ─────────────────────────────────────────────────────────────
#> Sample size: 500
#> Statistic: 0.916, p-value: 1
#> Verdict: cannot reject IV validity at 0.05

# x moves both the instrument and the outcome. The instrument is valid
# given x, and rejected without it.
x <- rnorm(n)
z <- rbinom(n, 1, plogis(2 * x))
d <- rbinom(n, 1, 0.3 + 0.2 * z)
y <- rnorm(n, mean = d + 2 * x)
iv_mw(y, d, z, n_boot = 200, parallel = FALSE)
#> 
#> ── Kitagawa (2015) ─────────────────────────────────────────────────────────────
#> Sample size: 500
#> Statistic: 5.23, p-value: < 0.005
#> Verdict: reject IV validity at 0.05
iv_mw(y, d, z, x = x, n_boot = 200, parallel = FALSE)
#> 
#> ── Mourifie-Wan (2017) inequalities ────────────────────────────────────────────
#> Sample size: 500
#> Statistic: 2.83, p-value: 0.92
#> Verdict: cannot reject IV validity at 0.05
# }
```
