# Using ivcheck with fixest

## Why this vignette matters

This vignette shows the drop-in integration: fit an IV model with
[`feols()`](https://lrberge.github.io/fixest/reference/feols.html), pass
it to
[`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md),
and get every applicable IV-validity test in one call.

If you are already using `fixest` for your paper, nothing about your
workflow changes. Add one line and your IV estimate comes with a
falsification test.

## Setup

``` r

library(ivcheck)
library(fixest)
```

## The Card (1995) proximity-to-college IV

Card’s (1995) classic IV for the return to schooling uses proximity to a
four-year college as an instrument for completed schooling. The bundled
`card1995` dataset holds the 3,010 men from the National Longitudinal
Survey of Young Men used by Card and by Kitagawa (2015, Table I).

``` r

data(card1995)
head(card1995[, c("lwage", "educ", "college", "near_college",
                  "age", "black", "south")])
#>      lwage educ college near_college age black south
#> 1 6.306275    7       0            0  29     1     0
#> 2 6.175867   12       0            0  27     0     0
#> 3 6.580639   12       0            0  34     0     0
#> 4 5.521461   11       0            1  27     0     0
#> 5 6.591674   12       0            1  34     0     0
#> 6 6.214608   12       0            1  26     0     0
```

Two variants are included: the continuous `educ` (years of schooling)
and a binary `college` indicator (`educ >= 16`) for use with tests that
require a binary treatment.

## The unconditional case: no exogenous controls

We start with the simplest specification: no exogenous controls in the
structural equation. This is the case
[`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
is designed for.

``` r

m_uncond <- feols(
  lwage ~ 1 | college ~ near_college,
  data = card1995
)
summary(m_uncond)
#> TSLS estimation: Second stage
#> |- D.V.   : lwage
#> |- Endo.  : college
#> |- Instr. : near_college
#> Dep. Var.: lwage
#> Observations: 3,010
#> Standard-errors: IID 
#>             Estimate Std. Error  t value  Pr(>|t|)    
#> (Intercept)  5.64468   0.157148 35.91938 < 2.2e-16 ***
#> fit_college  2.27373   0.575003  3.95429 7.853e-05 ***
#> ---
#> Signif. codes:  0 '***' 0.001 '**' 0.01 '*' 0.05 '.' 0.1 ' ' 1
#> RMSE: 1.00698   Adj. R2: 0.026448
#> F-test (1st stage), college: stat = 15.589, p = 8.051e-5, on 1 and 3,008 DoF.
#>                  Wu-Hausman: stat = 70.731, p < 2.2e-16 , on 1 and 3,007 DoF.
```

``` r

chk <- iv_check(m_uncond, n_boot = 500, parallel = FALSE)
print(chk)
#> 
#> ── IV validity diagnostic ──────────────────────────────────────────────────────
#> Kitagawa (2015): stat = 5.32, p < 0.002, reject
#> Mourifie-Wan (2017): stat = 5.32, p < 0.002, reject
#> Overall: at least one test rejects IV validity at 0.05.
```

[`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md)
inspects the model, detects that `college` is binary and `near_college`
is a discrete instrument, and runs Kitagawa (2015) and Mourifié and Wan
(2017). Without covariates
[`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
runs Kitagawa’s test, so the two agree.

### Bootstrap distribution

``` r

k <- iv_kitagawa(m_uncond, n_boot = 500, parallel = FALSE)
hist(k$boot_stats, breaks = 40, xlim = c(1, 6), xaxs = "i", yaxs = "i", las = 1,
     main = "Kitagawa bootstrap distribution (Card 1995, no controls)",
     xlab = "Largest studentised violation")
abline(v = k$statistic, col = "red", lwd = 2)
box(bty = "l")
```

![](figures/with-fixest-unnamed-chunk-6-1.png)

The red line is the statistic for Card’s data. It lies beyond every
bootstrap draw.

## The conditional case: one exogenous control

The test rejects, as it does in Kitagawa (2015), where the p-value is
0.00. Growing up near a college goes with living in a city and outside
the South, where wages were higher, so this is no surprise: Card’s
instrument is meant to be valid given demographic and regional controls.
Mourifié and Wan (2017) cover that case: the same inequalities as
Kitagawa’s, at each value of `X`.
[`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
tests them by comparing men with similar `X`.

The conditional path supports a single covariate. We start with age.

``` r

m_cond <- feols(
  lwage ~ age | college ~ near_college,
  data = card1995
)
```

[`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
is strictly the unconditional test and refuses fitted models that carry
controls:

``` r

iv_kitagawa(m_cond, n_boot = 100, parallel = FALSE)
#> Error in `abort_if_controls_present()`:
#> ! `iv_kitagawa()` is the unconditional Kitagawa (2015) test; it does not
#>   condition on controls.
#> ✖ Your fitted model has 1 exogenous control(s): 'age'.
#> ℹ Use `iv_mw()` on the same model for the conditional Mourifie-Wan (2017) test.
#> ℹ To force the unconditional test on these data, call `iv_kitagawa()` on raw
#>   `(y, d, z)` vectors.
```

The conditional test is
[`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md).
Dispatched on the same fitted model, it picks up the single covariate:

``` r

mw <- iv_mw(m_cond, n_boot = 500, parallel = FALSE)
print(mw)
#> 
#> ── Mourifie-Wan (2017) ─────────────────────────────────────────────────────────
#> Sample size: 3010
#> Statistic: 4.78, p-value: 0.01
#> Verdict: reject IV validity at 0.05
```

Age makes no difference: the test still rejects. (Versions up to 0.1.3
did not reject here. That was a fault in the test: see the news page.)

[`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md)
detects that the model has controls, leaves out Kitagawa with a message,
and reports
[`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
alone:

``` r

iv_check(m_cond, n_boot = 200, parallel = FALSE)
#> ℹ Kitagawa test skipped: fitted model has exogenous controls and
#>   `iv_kitagawa()` is unconditional.
#> ℹ The conditional Mourifie-Wan test is the right object here.
#> 
#> 
#> ── IV validity diagnostic ──────────────────────────────────────────────────────
#> 
#> Mourifie-Wan (2017): stat = 4.78, p < 0.005, reject
#> 
#> Overall: at least one test rejects IV validity at 0.05.
```

## Multivariate controls

With more than one control, both tests are skipped and
[`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md)
stops with a message saying why:

``` r

m_multi <- feols(
  lwage ~ smsa + smsa66 + black + south + south66 | college ~ near_college,
  data = card1995
)
iv_check(m_multi, n_boot = 100, parallel = FALSE)
#> ℹ Kitagawa test skipped: fitted model has exogenous controls and
#>   `iv_kitagawa()` is unconditional.
#> ℹ The conditional Mourifie-Wan test is the right object here.
#> ℹ Mourifie-Wan test skipped: the conditional path takes one control, and this
#>   model has 5.
#> ℹ With a binary instrument, refit with one control: the fitted probability of
#>   the instrument given all of them. See "Several covariates" in `?iv_mw()`.
#> Error in `iv_check()`:
#> ! No IV-validity test applies to a model with 5 exogenous controls.
#> ℹ Kitagawa is unconditional and the conditional Mourifie-Wan test takes one
#>   control.
#> ℹ With a binary instrument, refit with one control: the fitted probability of
#>   the instrument given all of them. See "Several covariates" in `?iv_mw()`.
```

With a binary instrument, the controls can be reduced to one number: the
probability of the instrument given all of them. If the instrument is
valid given the controls, it is also valid given that probability
(Rosenbaum and Rubin 1983). An index that predicts the *treatment* does
not have this property.

``` r

card1995$p_near <- fitted(glm(
  near_college ~ smsa + smsa66 + black + south + south66,
  family = binomial, data = card1995
))
m_index <- feols(
  lwage ~ p_near | college ~ near_college,
  data = card1995
)
iv_check(m_index, n_boot = 500, parallel = FALSE)
#> ℹ Kitagawa test skipped: fitted model has exogenous controls and
#>   `iv_kitagawa()` is unconditional.
#> ℹ The conditional Mourifie-Wan test is the right object here.
#> 
#> 
#> ── IV validity diagnostic ──────────────────────────────────────────────────────
#> 
#> Mourifie-Wan (2017): stat = 3.16, p = 0.764, pass
#> 
#> Overall: cannot reject IV validity at 0.05.
```

Given race and where the men lived, the test finds no violation.
Kitagawa (2015) reaches the same conclusion with the same five
covariates, by a different way of conditioning on them (p-values of
0.89, 0.71 and 0.91 for three trimming constants). This is what Card’s
argument needs, but it is not proof: the test may miss violations, and
the binary `college` treatment has a weak first stage once these
controls are in.

``` r

fitstat(m_index, "ivf")
#> F-test (1st stage), college: stat = 3.0823, p = 0.079248, on 1 and 3,007 DoF.
```

Another way is to split `X` into a few groups, run
[`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
within each, and apply a Bonferroni adjustment across groups. That tests
validity given the group only, so it can reject if `X` varies within a
group and matters.

## Combining with `modelsummary`

To put the p-value at the foot of a `modelsummary` table, add it as a
row:

``` r

modelsummary::modelsummary(
  list("IV estimate" = m_cond),
  output = "markdown", gof_map = "nobs",
  add_rows = data.frame("Mourifié-Wan p-value", sprintf("%.3f", mw$p_value))
)
```

|                      | IV estimate |
|----------------------|-------------|
| (Intercept)          | 4.907       |
|                      | (0.168)     |
| fit_college          | 2.162       |
|                      | (0.561)     |
| age                  | 0.027       |
|                      | (0.007)     |
| Num.Obs.             | 3010        |
| Mourifié-Wan p-value | 0.010       |

[`broom::glance()`](https://generics.r-lib.org/reference/glance.html)
turns any result into a one-row data frame per test, if you build tables
another way.

## The full workflow

In your paper’s replication code:

``` r

library(fixest)
library(ivcheck)

# ... data loading ...

# IV estimate (conditional on a single control)
m <- feols(y ~ x | d ~ z, data = df)

# IV validity diagnostic
chk <- iv_check(m)

# Report both in the paper
knitr::kable(chk$table)
```

## References

Card, D. (1995). Using Geographic Variation in College Proximity to
Estimate the Return to Schooling. In Christofides, L. N., Grant, E. K.
and Swidinsky, R. (eds), *Aspects of Labour Market Behaviour: Essays in
Honour of John Vanderkamp*. University of Toronto Press, 201-222.

Kitagawa, T. (2015). A Test for Instrument Validity. *Econometrica*
83(5): 2043-2063.

Mourifié, I. and Wan, Y. (2017). Testing Local Average Treatment Effect
Assumptions. *Review of Economics and Statistics* 99(2): 305-313.

Rosenbaum, P. R. and Rubin, D. B. (1983). The Central Role of the
Propensity Score in Observational Studies for Causal Effects.
*Biometrika* 70(1): 41-55.
