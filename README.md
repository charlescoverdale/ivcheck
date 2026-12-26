# ivcheck

<!-- badges: start -->
[![CRAN status](https://www.r-pkg.org/badges/version/ivcheck)](https://CRAN.R-project.org/package=ivcheck)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/ivcheck)](https://CRAN.R-project.org/package=ivcheck)
[![Total Downloads](https://cranlogs.r-pkg.org/badges/grand-total/ivcheck)](https://CRAN.R-project.org/package=ivcheck)
[![Lifecycle: stable](https://img.shields.io/badge/lifecycle-stable-brightgreen.svg)](https://lifecycle.r-lib.org/articles/stages.html#stable)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](https://opensource.org/licenses/MIT)
<!-- badges: end -->

## Introduction

A technical working paper for this package can be found [here](https://charlescoverdale.github.io/files/coverdale_ivcheck_2026.pdf).

`ivcheck` is an R package that tests the identifying assumptions behind instrumental variable (IV) estimation. It provides three published falsification tests as named R functions, with S3 methods for fitted `fixest` and `ivreg` models plus a one-shot wrapper that runs every applicable test in a single call.

Every applied IV paper rests on two assumptions about the instrument `Z`: the exclusion restriction (`Z` affects the outcome `Y` only through the endogenous treatment `D`) and monotonicity (no defiers). Under these assumptions plus independence, the IV estimand identifies the local average treatment effect (LATE) for compliers (Imbens and Angrist 1994). Both assumptions are untestable-looking in principle, but the methodological literature has derived testable implications on the joint distribution of `(Y, D, Z)`: Kitagawa (2015), Mourifie-Wan (2017), Frandsen-Lefgren-Leslie (2023). Rejection of these tests is evidence that at least one of exclusion or monotonicity has failed. Non-rejection is evidence of no detectable violation at the chosen level.

Applied IV research has not adopted these tests widely. Most empirical IV papers still argue identification by narrative ("my instrument is random-looking because X"), and referees are increasingly frustrated with this. The limiting factor has been tooling rather than conviction: Kitagawa's test ships as supplementary Matlab code, Mourifie-Wan relies on the Stata `clrtest` module, and Frandsen-Lefgren-Leslie ships a Stata SSC module called `testjfe`. None is in R. `ivcheck` closes that gap: two added lines to a `fixest::feols` call and you have a published falsification test ready for your paper's appendix.

## The current landscape

The R ecosystem for IV estimation is mature. [`fixest`](https://cran.r-project.org/package=fixest) is the dominant package for fast fixed-effects IV estimation via `feols(y ~ x | d ~ z)`. [`ivreg`](https://cran.r-project.org/package=ivreg) provides classical 2SLS with Wu-Hausman, Sargan, and weak-IV F tests. [`ivmodel`](https://cran.r-project.org/package=ivmodel) covers k-class estimators and weak-IV-robust confidence intervals. [`ivDiag`](https://cran.r-project.org/package=ivDiag) (Lal, Lockhart, Xu, and Zu 2024, *Political Analysis*) implements effective-F and Anderson-Rubin diagnostics, valid-t and local-to-zero tests, plus sensitivity analysis.

None of these packages implements the LATE-validity family of falsification tests. Applied researchers who want their IV design formally tested have had to choose between writing a one-off replication script from the original paper's methodology section, switching to Stata for the test and back to R for the rest of the analysis, or not running the test at all. The third option has dominated.

`ivcheck` is the first R-native implementation of the LATE-validity family. What is implemented:

- **Kitagawa**: the variance-weighted statistic of equation 2.1 and the pooled bootstrap of the paper (Algorithms 2.1 and 3.1).
- **Mourifie-Wan with a covariate**: their inequalities, estimated by series regression. Critical values come from redrawing the instrument given the covariate, not from the Chernozhukov-Lee-Rosen bounds the paper uses.
- **Frandsen-Lefgren-Leslie**: the asymptotic chi-squared test of the outcome-propensity function, without the bounded-slope part of the published test. The version for multivalued treatment is a generalisation; the binary case is the published result.

All three work on fitted `fixest` and `ivreg` models.

## Installation

```r
install.packages("ivcheck")

# Development version from GitHub
# install.packages("devtools")
devtools::install_github("charlescoverdale/ivcheck")
```

## Quick start

```r
library(fixest)
library(ivcheck)

data(card1995)
m <- feols(lwage ~ 1 | college ~ near_college, data = card1995)
iv_check(m, n_boot = 500)
#> -- IV validity diagnostic ------------------------------------------------------
#> Kitagawa (2015): stat = 5.25, p < 0.002, reject
#> Mourifie-Wan (2017): stat = 5.25, p < 0.002, reject
#> Overall: at least one test rejects IV validity at 0.05.
```

Two added lines, and a falsification test a referee is likely to ask about. The rejection says that living near a college is not a valid instrument for a college degree when nothing is controlled for. The end-to-end example below adds controls.

## Walkthrough

Output lines prefixed with `#>` show what the console prints.

### A single test on raw vectors

```r
library(ivcheck)

set.seed(1)
n <- 500
z <- sample(0:1, n, replace = TRUE)
d <- rbinom(n, 1, 0.3 + 0.4 * z)
y <- rnorm(n, mean = d)

k <- iv_kitagawa(y, d, z, n_boot = 500)
print(k)
#>
#> -- Kitagawa (2015) -----------------------------------------------------------
#> Sample size: 500
#> Statistic: 0.916, p-value: 1
#> Verdict: cannot reject IV validity at 0.05
```

The p-value comes from the pooled bootstrap of Kitagawa (2015): both instrument cells are redrawn from the combined sample and the whole statistic is recomputed. With `parallel = TRUE` (the default) replications run across cores on POSIX systems.

### With covariates (Mourifie-Wan)

```r
x <- rnorm(n)
mw <- iv_mw(y, d, z, x = x, n_boot = 500)
print(mw)
```

`iv_mw()` with a covariate estimates the joint distribution of `Y` and `D` given `X` in each instrument cell by a cubic series regression. The statistic is the largest violation relative to its robust standard error, over intervals of `Y` and values of `X`, and in the average over `X`. Critical values come from redrawing the instrument from its estimated probability given `X`. Without covariates it is the variance-weighted Kitagawa test.

### Judge designs (Frandsen-Lefgren-Leslie)

```r
set.seed(1)
n <- 2000
judge <- sample.int(20, n, replace = TRUE)
d <- rbinom(n, 1, 0.3 + 0.02 * judge)
y <- rnorm(n, mean = d)

jfe <- iv_testjfe(y, d, judge, n_boot = 500)
```

Designs where the instrument is a set of mutually exclusive dummies (judge, caseworker, examiner) need a purpose-built test. `iv_testjfe()` fits a weighted-LS regression of per-judge `mu_j` on per-judge `p_j` and tests linearity via chi-squared with `K - 2` degrees of freedom (default) or multiplier bootstrap (`method = "bootstrap"`). Linearity follows from exclusion and monotonicity when complier effects are constant; `basis_order > 1` relaxes it for binary treatment. Multivalued treatment is supported by a direct generalisation of the Frandsen-Lefgren-Leslie statistic, which needs constant effects within each treatment margin (they may differ across margins); the binary case is the published result.

### One-shot diagnostic on a fitted model

```r
library(fixest)

df <- data.frame(z = z, d = d, y = y, x = x)
m  <- feols(y ~ x | d ~ z, data = df)

iv_check(m, n_boot = 500)
```

`iv_check()` detects which tests are applicable from the model structure (binary versus multivalued D, discrete versus judge-style Z, presence and dimensionality of exogenous controls) and runs only the applicable ones. `iv_kitagawa()` is the unconditional test, so it is skipped when the model carries any exogenous control; `iv_mw()` is the conditional test and takes one covariate (see `?iv_mw` for reducing several to one). Works identically on `ivreg::ivreg()` objects.

### Power planning

```r
pw <- iv_power(y, d, z, method = "kitagawa", n_sims = 200)
```

Simulates data under a parametric exclusion violation and reports rejection probability at a grid of deviation sizes. Useful when choosing between candidate tests on the same design, or planning a minimum sample size for a study.

## Example: end-to-end with Card (1995)

Is living near a four-year college a valid instrument for a college degree?

```r
library(ivcheck)
library(fixest)

data(card1995)   # bundled

# No controls: rejected.
m0 <- feols(lwage ~ 1 | college ~ near_college, data = card1995)
set.seed(1)
iv_check(m0, n_boot = 1000)
#> -- IV validity diagnostic ------------------------------------------------------
#> Kitagawa (2015): stat = 5.25, p < 0.001, reject
#> Mourifie-Wan (2017): stat = 5.25, p = 0.001, reject
#> Overall: at least one test rejects IV validity at 0.05.

# Conditional on age: still rejected.
m1 <- feols(lwage ~ age | college ~ near_college, data = card1995)
set.seed(1)
iv_check(m1, n_boot = 1000)
#> -- IV validity diagnostic ------------------------------------------------------
#> Mourifie-Wan (2017): stat = 5.01, p = 0.004, reject
#> Overall: at least one test rejects IV validity at 0.05.

# Conditional on where and who: the probability of living near a college,
# given age, race, region and metropolitan status.
card1995$p_near <- fitted(glm(near_college ~ age + black + south + smsa,
                              family = binomial, data = card1995))
m2 <- feols(lwage ~ p_near | college ~ near_college, data = card1995)
set.seed(1)
iv_check(m2, n_boot = 1000)
#> -- IV validity diagnostic ------------------------------------------------------
#> Mourifie-Wan (2017): stat = 3.18, p = 0.763, pass
#> Overall: cannot reject IV validity at 0.05.
```

Men who grew up near a college more often live in cities and outside the South, where wages are higher. Without controls the test picks this up, and controlling for age does not help. Given the probability of living near a college, the test finds no violation. That is what Card's argument needs, but it does not prove the instrument valid. The first stage for this binary treatment is also weak once the controls are in (F = 1.6), so the IV estimate says little either way.

Versions up to 0.1.3 reported no violation given age alone (p = 0.71). That was a fault in the test, not a property of the data: see `NEWS.md`.

This is a test of the binary `college = (educ >= 16)` discretisation, not Card's original continuous-schooling IV. Inspect `result$binding` to see which outcome interval carries the violation when a rejection occurs.

## Functions

| Function | Purpose |
|---|---|
| `iv_kitagawa()` | Kitagawa (2015) variance-weighted KS test. Extends to multivalued D via Sun (2023). |
| `iv_mw()` | Mourifie-Wan (2017) conditional-inequality test. Takes one covariate. |
| `iv_testjfe()` | Frandsen-Lefgren-Leslie (2023) test for judge / group IV designs. Supports multivalued treatment. |
| `iv_check()` | Wrapper that auto-detects applicable tests and runs them on a fitted IV model. |
| `iv_power()` | Monte Carlo power curve for sample-size planning. |

## Limitations

Read before using in published work.

### Scope

- **Continuous instruments.** All three tests require a discrete `Z`. For continuous instruments, discretise into quantile bins (quartiles or quintiles) before passing to `iv_kitagawa` or `iv_mw`. A formal nonparametric continuous-`Z` extension is on the v0.2.0 roadmap.
- **Fuzzy regression discontinuity.** FRD has its own testable implications at the cutoff (Arai, Hsu, Kitagawa, Mourifie, and Wan 2022). Handling them requires different infrastructure (running variable, bandwidth selection, bias correction) that does not fit the current fitted-IV-model spine; a dedicated `iv_frd()` function is planned for v0.2.0.
- **`iv_mw` with covariates under weights.** The `weights` argument is fully implemented for `iv_kitagawa`, `iv_testjfe`, and the no-covariate path of `iv_mw`. With a covariate, `iv_mw` ignores weights, with a warning; planned for v0.2.1.
- **Fixed-effects IV models.** `iv_kitagawa`, `iv_mw`, and `iv_testjfe` dispatched on a `fixest` model with `| FE |` aborts with a clear error. The discrete-Z tests operate on the raw (Y, D, Z) joint distribution; within-FE residualisation destroys the discrete structure of Z. For `iv_testjfe`, pass the fixed effects as dummies in `x`. For the other two, with a binary instrument and a few large groups, pass the share with `Z = 1` in each row's group as the one covariate of `iv_mw`. A proper stratified-by-FE variant is on the v0.2.0 roadmap.
- **Multivariate conditioning in `iv_mw`.** The conditional path supports a single covariate. With a binary instrument, several covariates can be reduced to one: the fitted probability of the instrument given all of them. A tensor-product basis for multivariate `x` is planned for v0.2.0. Multivariate `x` aborts rather than silently dropping additional columns.
- **Sun (2023) unordered multivalued D.** Supported via `treatment_order = "unordered"` plus a user-supplied `monotonicity_set` (a data frame with columns `d`, `z_from`, `z_to` encoding the direction of the monotonicity restriction per Sun's Assumption 2.4(iii)). See `?iv_kitagawa` for an example.

### Interpretation

- **Non-rejection is not proof of validity.** The tests have power against violations in the observable conditional distributions but are silent on violations that cancel out across subgroups.
- **Kitagawa vs Mourifie-Wan with covariates.** If the exclusion restriction is only plausible conditional on `X`, run `iv_mw` with `x`. `iv_kitagawa()` is strictly the unconditional test: dispatched on a fitted model with exogenous controls, it errors with a pointer to `iv_mw()`, rather than silently dropping the controls (which earlier versions did and which produced misleading non-rejections; fixed in v0.1.2).
- **Many-instrument / judge regimes.** For 20+ judge levels, prefer `iv_testjfe` over `iv_kitagawa`; the KS test loses power rapidly as `|Z|` grows.
- **Bootstrap size.** `n_boot = 1000` (default) is fine for publication-grade p-values. Cut to 200 for exploration; raise to 5000 if reporting p-values to three decimal places.
- **Size.** In simulations with a valid instrument, the 5% test rejected at most 5.8% of the time for `iv_kitagawa` (135 designs, 300 to 2,000 observations) and at most 6.4% for `iv_mw` with a covariate (69 designs, 500 or 2,000 observations). The designs have 5 to 50% of the sample at `Z = 1`, continuous, discrete and tied outcomes, and no, a weak or a strong first stage. The Monte Carlo standard error is 1 point. In the same designs, versions up to 0.1.3 rejected as often as 77% and 90% of the time.
- **Small cells have little power.** With 60 of 600 observations at `Z = 1` and a weak first stage, `iv_kitagawa` found a large violation in 6% of samples; with 200 of 2,000, in 98%.
- **The `se_floor` trimming constant (Kitagawa's `\xi`) has a material impact on finite-sample size.** The default is 0.15, raised from the paper's informally-recommended 0.05-0.1 range after Monte Carlo showed that smaller floors produce anti-conservative size under skewed Z-cell distributions with weak first stages. Users reproducing Kitagawa's published examples can set `se_floor = 0.1`.

## Related packages

| Package | Description |
|---|---|
| [`predictset`](https://github.com/charlescoverdale/predictset) | Conformal prediction intervals (uncertainty around treatment effects) |
| [`nowcast`](https://github.com/charlescoverdale/nowcast) | Economic nowcasting |
| [`mpshock`](https://github.com/charlescoverdale/mpshock) | Monetary policy shock series (commonly used as instruments) |
| [`inequality`](https://github.com/charlescoverdale/inequality) | Inequality measurement (distributional treatment effects) |
| [`fixest`](https://cran.r-project.org/package=fixest) | Fast IV estimation via `feols(y ~ x \| d ~ z)` (upstream from `ivcheck`) |
| [`ivreg`](https://cran.r-project.org/package=ivreg) | 2SLS with Wu-Hausman, Sargan, weak-IV F (upstream from `ivcheck`) |
| [`ivmodel`](https://cran.r-project.org/package=ivmodel) | k-class estimators, weak-IV robust CIs, sensitivity analysis |
| [`ivDiag`](https://cran.r-project.org/package=ivDiag) | Effective F, Anderson-Rubin, valid-t, local-to-zero tests |
| [`magentabook`](https://github.com/charlescoverdale/magentabook) | HM Treasury Magenta Book evaluation primitives (impact evaluation design and reporting) |

`ivcheck` complements rather than competes with these. `fixest` or `ivreg` does the estimation, `ivDiag` does weak-IV post-estimation diagnostics, and `ivcheck` does LATE-assumption falsification.

## Issues and requests

Report bugs or request additional tests at [GitHub Issues](https://github.com/charlescoverdale/ivcheck/issues). Pull requests implementing additional IV-validity tests from the literature are welcome; please include a reference to the original paper and a reproduction test against its empirical example.

## References

Cite both the package and the paper for the test you use; `citation("ivcheck")` prints the full set.

- `iv_kitagawa()`: Kitagawa (2015), *Econometrica* 83(5): 2043-2063 (multivalued `D` via Sun 2023, *Journal of Econometrics* 237(2): 105523).
- `iv_mw()`: Mourifié and Wan (2017), *Review of Economics and Statistics* 99(2): 305-313.
- `iv_testjfe()`: Frandsen, Lefgren and Leslie (2023), *American Economic Review* 113(1): 253-277.

## Keywords

instrumental variables, LATE, causal inference, exclusion restriction, monotonicity, specification testing, falsification, judge IV, Kitagawa test, Mourifie-Wan test, FLL test, econometrics.
