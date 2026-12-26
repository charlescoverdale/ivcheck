# ivcheck

## Introduction

A technical working paper for this package can be found
[here](https://charlescoverdale.github.io/files/coverdale_ivcheck_2026.pdf).

`ivcheck` is an R package that tests the identifying assumptions behind
instrumental variable (IV) estimation. It provides three published
falsification tests as named R functions, with S3 methods for fitted
`fixest` and `ivreg` models plus a one-shot wrapper that runs every
applicable test in a single call.

Every applied IV paper rests on two assumptions about the instrument
`Z`: the exclusion restriction (`Z` affects the outcome `Y` only through
the endogenous treatment `D`) and monotonicity (no defiers). Under these
assumptions plus independence, the IV estimand identifies the local
average treatment effect (LATE) for compliers (Imbens and Angrist 1994).
Both assumptions are untestable-looking in principle, but the
methodological literature has derived testable implications on the joint
distribution of `(Y, D, Z)`: Kitagawa (2015), Mourifie-Wan (2017),
Frandsen-Lefgren-Leslie (2023). Rejection of these tests is evidence
that at least one of exclusion or monotonicity has failed. Non-rejection
is evidence of no detectable violation at the chosen level.

The code for these tests is scattered. Mourifie and Wan use the Stata
command `clrtest`; Frandsen, Lefgren and Leslie have a Stata module,
`testjfe`; Carr and Kitagawa have an R package on GitHub. `ivcheck` runs
all three in R on the model you already have: one line after a
[`fixest::feols`](https://lrberge.github.io/fixest/reference/feols.html)
call gives a falsification test for a paper’s appendix.

## The current landscape

The R ecosystem for IV estimation is mature.
[`fixest`](https://cran.r-project.org/package=fixest) fits IV models
with fixed effects via `feols(y ~ x | d ~ z)`.
[`ivreg`](https://cran.r-project.org/package=ivreg) provides classical
2SLS with Wu-Hausman, Sargan, and weak-IV F tests.
[`ivmodel`](https://cran.r-project.org/package=ivmodel) covers k-class
estimators and weak-IV-robust confidence intervals.
[`ivDiag`](https://cran.r-project.org/package=ivDiag) (Lal, Lockhart,
Xu, and Zu 2024, *Political Analysis*) implements effective-F and
Anderson-Rubin diagnostics, the tF procedure and local-to-zero
sensitivity tests.

These packages do not test exclusion and monotonicity. `ivcheck` does.
So do three packages on GitHub:
[`TestforInstrumentValidity`](https://github.com/CarrThomas/TestforInstrumentValidity),
Kitagawa’s test with covariates, which he co-wrote;
[`LATEtest`](https://github.com/farbmacher/LATEtest), which looks for
violations of the same inequalities with causal forests; and
[`ivtest`](https://github.com/martin-andresen/ivtest), which tests these
and other conditions with sample splitting and machine learning. The
last two can search over many covariates, so prefer them if you have
many. On CRAN, [`ivcrtest`](https://cran.r-project.org/package=ivcrtest)
and [`RPIV`](https://cran.r-project.org/package=RPIV) test other
conditions on an instrument.

What is implemented here:

- **Kitagawa**: the variance-weighted statistic of equation 2.1 and the
  pooled bootstrap of the paper (Algorithms 2.1 and 3.1).
- **Mourifie-Wan with a covariate**: their inequalities, compared
  between rows with similar values of the covariate. Critical values
  come from shuffling the instrument among those rows, not from the
  Chernozhukov-Lee-Rosen bounds the paper uses.
- **Frandsen-Lefgren-Leslie**: the asymptotic chi-squared test of the
  outcome-propensity function, without the bounded-slope part of the
  published test. The version for multivalued treatment is a
  generalisation; the binary case is the published result.

All three work on fitted `fixest` and `ivreg` models.

## Installation

``` r

install.packages("ivcheck")

# Development version from GitHub
devtools::install_github("charlescoverdale/ivcheck")
```

## Quick start

``` r

library(fixest)
library(ivcheck)

data(card1995)
m <- feols(lwage ~ 1 | college ~ near_college, data = card1995)
set.seed(1)
iv_check(m, n_boot = 1000)
#> -- IV validity diagnostic ------------------------------------------------------
#> Kitagawa (2015): stat = 5.32, p < 0.001, reject
#> Mourifie-Wan (2017): stat = 5.32, p < 0.001, reject
#> Overall: at least one test rejects IV validity at 0.05.
```

The rejection says that living near a college is not a valid instrument
for a college degree when nothing is controlled for. The Card example
below adds controls.

## Walkthrough

### A single test on raw vectors

``` r

set.seed(1)
n <- 500
z <- sample(0:1, n, replace = TRUE)
d <- rbinom(n, 1, 0.3 + 0.4 * z)
y <- rnorm(n, mean = d)

iv_kitagawa(y, d, z, n_boot = 1000)
#> 
#> -- Kitagawa (2015) -------------------------------------------------------------
#> Sample size: 500
#> Statistic: 0.916, p-value: 1
#> Verdict: cannot reject IV validity at 0.05
```

The p-value comes from the pooled bootstrap of Kitagawa (2015): both
instrument cells are redrawn from the combined sample and the whole
statistic is recomputed. With `parallel = TRUE` (the default)
replications run across cores on POSIX systems.

### With covariates (Mourifie-Wan)

``` r

x <- rnorm(n)
iv_mw(y, d, z, x = x, n_boot = 500)
#> 
#> -- Mourifie-Wan (2017) ---------------------------------------------------------
#> Sample size: 500
#> Statistic: 2.25, p-value: 1
#> Verdict: cannot reject IV validity at 0.05
```

[`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
with a covariate compares rows that have similar `X` and different `Z`.
The statistic is the largest violation relative to its standard error,
over intervals of `Y` and ranges of `X`. Critical values come from
shuffling the instrument among rows with similar `X`. Nothing has to be
assumed about how `Y`, `D` or `Z` depend on `X`. Without covariates it
is the variance-weighted Kitagawa test.

### Judge designs (Frandsen-Lefgren-Leslie)

``` r

set.seed(1)
n <- 2000
judge <- sample.int(20, n, replace = TRUE)
d_judge <- rbinom(n, 1, 0.3 + 0.02 * judge)
y_judge <- rnorm(n, mean = d_judge)

iv_testjfe(y_judge, d_judge, judge, n_boot = 500)
#> 
#> -- Frandsen-Lefgren-Leslie (2023) ----------------------------------------------
#> Sample size: 2000
#> Statistic: 27.2, p-value: 0.0751
#> Verdict: cannot reject IV validity at 0.05
```

Designs where the instrument is a set of mutually exclusive dummies
(judge, caseworker, examiner) need a purpose-built test.
[`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
fits a weighted-LS regression of per-judge `mu_j` on per-judge `p_j` and
tests linearity via chi-squared with `K - 2` degrees of freedom
(default) or multiplier bootstrap (`method = "bootstrap"`). Linearity
follows from exclusion and monotonicity when complier effects are
constant; `basis_order > 1` relaxes it for binary treatment. Multivalued
treatment is supported by a direct generalisation of the
Frandsen-Lefgren-Leslie statistic, which needs constant effects within
each treatment margin (they may differ across margins); the binary case
is the published result.

### One-shot diagnostic on a fitted model

``` r

df <- data.frame(y, d, z, x)
m_x <- feols(y ~ x | d ~ z, data = df)
iv_check(m_x, n_boot = 500)
#> i Kitagawa test skipped: fitted model has exogenous controls and
#>   `iv_kitagawa()` is unconditional.
#> i The conditional Mourifie-Wan test is the right object here.
#> 
#> 
#> -- IV validity diagnostic ------------------------------------------------------
#> 
#> Mourifie-Wan (2017): stat = 2.25, p = 1, pass
#> 
#> Overall: cannot reject IV validity at 0.05.
```

[`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md)
detects which tests are applicable from the model structure (binary
versus multivalued D, discrete versus judge-style Z, presence and
dimensionality of exogenous controls) and runs only the applicable ones.
[`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
is the unconditional test, so it is skipped when the model carries any
exogenous control;
[`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
is the conditional test and takes one covariate (see
[`?iv_mw`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
for reducing several to one). It works identically on
[`ivreg::ivreg()`](https://zeileis.github.io/ivreg/reference/ivreg.html)
objects.

### Power planning

``` r

iv_power(y, d, z, method = "kitagawa", n_sims = 200, delta_grid = c(0, 0.5, 1, 1.5))
#>   delta power
#> 1   0.0 0.000
#> 2   0.5 0.000
#> 3   1.0 0.360
#> 4   1.5 0.975
```

Simulates data under a parametric exclusion violation and reports
rejection probability at a grid of deviation sizes. Useful when choosing
between candidate tests on the same design, or planning a minimum sample
size for a study.

## Example: Card (1995)

Is living near a four-year college a valid instrument for a college
degree? Kitagawa (2015, Table I) tested this without covariates and with
five of them. The bundled data are the same 3,010 men.

``` r

# No controls
m0 <- feols(lwage ~ 1 | college ~ near_college, data = card1995)
set.seed(1)
iv_check(m0, n_boot = 1000)
#> 
#> -- IV validity diagnostic ------------------------------------------------------
#> Kitagawa (2015): stat = 5.32, p < 0.001, reject
#> Mourifie-Wan (2017): stat = 5.32, p < 0.001, reject
#> Overall: at least one test rejects IV validity at 0.05.

# Given race, region and city in 1966 and 1976. iv_mw() takes one covariate:
# with a binary instrument, use its probability given all of them.
card1995$p_near <- fitted(glm(
  near_college ~ smsa + smsa66 + black + south + south66,
  family = binomial, data = card1995
))
m1 <- feols(lwage ~ p_near | college ~ near_college, data = card1995)
set.seed(1)
iv_check(m1, n_boot = 1000)
#> i Kitagawa test skipped: fitted model has exogenous controls and
#>   `iv_kitagawa()` is unconditional.
#> i The conditional Mourifie-Wan test is the right object here.
#> 
#> -- IV validity diagnostic ------------------------------------------------------
#> Mourifie-Wan (2017): stat = 3.16, p = 0.776, pass
#> Overall: cannot reject IV validity at 0.05.
```

Kitagawa’s p-values are 0.00 without covariates, and 0.89, 0.71 and 0.91
with them for three trimming constants. His way of conditioning differs,
so those last numbers are not expected to match, but the conclusions are
the same. Men who grew up near a college more often live in cities and
outside the South, where wages are higher. Once that is allowed for, the
test finds no violation. That does not prove the instrument valid. With
these controls the first stage for this binary treatment is also weak (F
= 3.1).

Versions up to 0.1.3 reported no violation given age alone (p = 0.71),
and this page read that as support for the instrument. It was a fault in
the test: given age alone the instrument is rejected. See `NEWS.md`.

This is a test of the binary `college = (educ >= 16)` discretisation,
not Card’s original continuous-schooling IV. Inspect `result$binding` to
see which outcome interval carries the violation when a rejection
occurs.

## Functions

| Function | Purpose |
|----|----|
| [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md) | Kitagawa (2015) variance-weighted KS test. Extends to multivalued D via Sun (2023). |
| [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md) | Mourifie-Wan (2017) conditional-inequality test. Takes one covariate. |
| [`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md) | Frandsen-Lefgren-Leslie (2023) test for judge / group IV designs. Supports multivalued treatment. |
| [`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md) | Wrapper that auto-detects applicable tests and runs them on a fitted IV model. |
| [`iv_power()`](https://charlescoverdale.github.io/ivcheck/reference/iv_power.md) | Monte Carlo power curve for sample-size planning. |

## Limitations

Read before using in published work.

### Scope

- **Continuous instruments.** All three tests need a discrete `Z`. Cut a
  continuous one into quantile bins (quarters or fifths) first.
- **Fuzzy regression discontinuity.** It has its own testable
  implications at the cutoff (Arai, Hsu, Kitagawa, Mourifie, and Wan
  2022), which this package does not test.
- **`iv_mw` with a covariate and weights.** `iv_mw` with a covariate
  ignores weights, with a warning. Weights work in `iv_kitagawa`,
  `iv_testjfe` and `iv_mw` without a covariate.
- **Fixed-effects IV models.** The tests stop with an error on a
  `fixest` model with fixed effects (`| FE |`). They need the values of
  `Z` themselves, and subtracting group means destroys them. For
  `iv_testjfe`, pass the fixed effects as dummies in `x`. For `iv_mw`,
  if every group has at least five rows, pass the group’s number as `x`:
  rows are then compared only within their own group, whatever the
  numbering.
- **Several covariates in `iv_mw`.** It takes one. With a binary
  instrument, several can be reduced to one: the fitted probability of
  the instrument given all of them. More than one column stops with an
  error.
- **Sun (2023) unordered multivalued D.** Supported via
  `treatment_order = "unordered"` plus a user-supplied
  `monotonicity_set` (a data frame with columns `d`, `z_from`, `z_to`
  encoding the direction of the monotonicity restriction per Sun’s
  Assumption 2.4(iii)). See
  [`?iv_kitagawa`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
  for an example.

### Interpretation

- **Non-rejection is not proof of validity.** The tests have power
  against violations in the observable conditional distributions but are
  silent on violations that cancel out across subgroups.
- **Kitagawa vs Mourifie-Wan with covariates.** If the exclusion
  restriction is only plausible conditional on `X`, run `iv_mw` with
  `x`.
  [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
  is strictly the unconditional test: dispatched on a fitted model with
  exogenous controls, it errors with a pointer to
  [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md),
  rather than silently dropping the controls (which earlier versions did
  and which produced misleading non-rejections; fixed in v0.1.2).
- **Many-instrument / judge regimes.** For 20+ judge levels, prefer
  `iv_testjfe` over `iv_kitagawa`; the Kitagawa test compares every pair
  of judges and has little power when each judge has few cases.
- **Bootstrap size.** `n_boot = 1000` (default) is fine for
  publication-grade p-values. Cut to 200 for exploration; raise to 5000
  if reporting p-values to three decimal places.
- **Size.** In simulations with a valid instrument, the 5% test rejected
  at most 5.8% of the time for `iv_kitagawa` (135 designs, 300 to 2,000
  observations) and at most 4.6% for `iv_mw` with a covariate (137
  designs, 200 to 2,000 observations). The designs have 5 to 50% of the
  sample at `Z = 1`, continuous, discrete and tied outcomes, and no, a
  weak or a strong first stage. The Monte Carlo standard error is at
  most 1 point. In designs like these, versions up to 0.1.3 rejected as
  often as 77% and 90% of the time.
- **Small cells have little power.** With 60 of 600 observations at
  `Z = 1` and a weak first stage, `iv_kitagawa` found a large violation
  in 6% of samples; with 200 of 2,000, in 98%.
- **The `se_floor` trimming constant (Kitagawa’s xi)** is 0.15 by
  default, above the 0.05 to 0.1 the paper suggests. It was raised to
  limit false rejections by the bootstrap used up to version 0.1.3. With
  the present bootstrap it hardly matters for size: at most 5.2% for
  floors from 0.01 to 0.15 in 18 designs. Kitagawa’s Table I uses 0.07,
  0.3 and 1.

## Related packages

| Package | Description |
|----|----|
| [`predictset`](https://github.com/charlescoverdale/predictset) | Conformal prediction intervals (uncertainty around treatment effects) |
| [`nowcast`](https://github.com/charlescoverdale/nowcast) | Economic nowcasting |
| [`mpshock`](https://github.com/charlescoverdale/mpshock) | Monetary policy shock series (commonly used as instruments) |
| [`inequality`](https://github.com/charlescoverdale/inequality) | Inequality measurement (distributional treatment effects) |
| [`fixest`](https://cran.r-project.org/package=fixest) | Fast IV estimation via `feols(y ~ x \| d ~ z)` (upstream from `ivcheck`) |
| [`ivreg`](https://cran.r-project.org/package=ivreg) | 2SLS with Wu-Hausman, Sargan, weak-IV F (upstream from `ivcheck`) |
| [`ivmodel`](https://cran.r-project.org/package=ivmodel) | k-class estimators, weak-IV robust CIs, sensitivity analysis |
| [`ivDiag`](https://cran.r-project.org/package=ivDiag) | Effective F, Anderson-Rubin, valid-t, local-to-zero tests |
| [`magentabook`](https://github.com/charlescoverdale/magentabook) | HM Treasury Magenta Book evaluation primitives (impact evaluation design and reporting) |

`ivcheck` complements rather than competes with these. `fixest` or
`ivreg` does the estimation, `ivDiag` does weak-IV post-estimation
diagnostics, and `ivcheck` does LATE-assumption falsification.

## Issues and requests

Report bugs or request additional tests at [GitHub
Issues](https://github.com/charlescoverdale/ivcheck/issues). Pull
requests implementing additional IV-validity tests from the literature
are welcome; please include a reference to the original paper and a
reproduction test against its empirical example.

## References

Cite both the package and the paper for the test you use;
`citation("ivcheck")` prints the full set.

- [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md):
  Kitagawa (2015), *Econometrica* 83(5): 2043-2063 (multivalued `D` via
  Sun 2023, *Journal of Econometrics* 237(2): 105523).
- [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md):
  Mourifié and Wan (2017), *Review of Economics and Statistics* 99(2):
  305-313.
- [`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md):
  Frandsen, Lefgren and Leslie (2023), *American Economic Review*
  113(1): 253-277.

## Keywords

instrumental variables, LATE, causal inference, exclusion restriction,
monotonicity, specification testing, falsification, judge IV, Kitagawa
test, Mourifie-Wan test, FLL test, econometrics.
