# Getting started with ivcheck

## What this package does

`ivcheck` tests the assumptions that let an instrumental variable (IV)
model identify a local average treatment effect, or LATE (Imbens and
Angrist 1994). The instrument is as good as randomly assigned, it
affects the outcome only through the treatment (the exclusion
restriction), and it never pushes anyone away from the treatment
(monotonicity). The package has three tests from the literature:

- [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md):
  Kitagawa (2015), binary treatment with a discrete instrument.
- [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md):
  Mourifié and Wan (2017), the same case with a covariate.
- [`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md):
  Frandsen, Lefgren, and Leslie (2023), the judge-fixed-effects design
  where the instrument is a set of mutually exclusive dummies.

There is also a one-shot wrapper
[`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md)
that inspects a fitted IV model and runs every applicable test.

This vignette walks through the raw-vector interface. See
[`vignette("with-fixest")`](https://charlescoverdale.github.io/ivcheck/articles/with-fixest.md)
for the fitted-model interface and
[`vignette("judge-designs")`](https://charlescoverdale.github.io/ivcheck/articles/judge-designs.md)
for the judge case.

## A first call

``` r

library(ivcheck)

set.seed(1)
n <- 500
z <- sample(0:1, n, replace = TRUE)
d <- rbinom(n, 1, 0.3 + 0.4 * z)
y <- rnorm(n, mean = d)

result <- iv_kitagawa(y, d, z, n_boot = 500, parallel = FALSE)
print(result)
#> 
#> ── Kitagawa (2015) ─────────────────────────────────────────────────────────────
#> Sample size: 500
#> Statistic: 0.916, p-value: 1
#> Verdict: cannot reject IV validity at 0.05
```

The first stage `Pr(D = 1 | Z = 1) - Pr(D = 1 | Z = 0) = 0.4` is strong.
Y depends only on the observed treatment, so the IV is valid by
construction. The test does not reject.

## Anatomy of the returned object

``` r

str(result, max.level = 1)
#> List of 16
#>  $ test              : chr "Kitagawa (2015)"
#>  $ statistic         : num 0.916
#>  $ p_value           : num 1
#>  $ alpha             : num 0.05
#>  $ n_boot            : num 500
#>  $ boot_stats        : num [1:500] 3.06 2.99 2.75 2.3 2.11 ...
#>  $ binding           :List of 5
#>  $ weighting         : chr "variance"
#>  $ bootstrap         : chr "pooled"
#>  $ multiplier        : chr NA
#>  $ treatment_order   : chr "ordered"
#>  $ n_treatment_levels: int 2
#>  $ multivalued       : logi FALSE
#>  $ reversed          : logi FALSE
#>  $ n                 : int 500
#>  $ call              : language iv_kitagawa.default(y, d, z, n_boot = 500, parallel = FALSE)
#>  - attr(*, "class")= chr "iv_test"
```

The main elements of the `iv_test` object:

- `test`: a human-readable name
- `statistic`: the observed test statistic (the largest violation,
  divided by its standard error)
- `p_value`: bootstrap p-value
- `alpha`: the level supplied to the call
- `n_boot`: number of bootstrap replications used
- `boot_stats`: the vector of bootstrap statistics (useful for
  diagnostics)
- `binding`: the instrument values, treatment status and outcome
  interval at which the largest violation occurs
- `bootstrap`: `"pooled"`, the bootstrap of Kitagawa (2015)
- `reversed`: whether the p-value comes from the reverse of the
  estimated first-stage direction (see
  [`?iv_kitagawa`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md))
- `n`: sample size
- `call`: the matched call

The full bootstrap distribution is retained so you can draw your own
conclusions at a different significance level without rerunning the
simulation:

``` r

quantile(result$boot_stats, c(0.9, 0.95, 0.99))
#>      90%      95%      99% 
#> 3.321052 3.524769 4.046667
```

## Detecting a clear violation

A direct effect of the instrument on the outcome, conditional on the
treatment, violates the exclusion restriction. Under a moderately strong
violation the Kitagawa statistic starts to grow and the p-value drops.

``` r

set.seed(2)
n <- 1500
z <- sample(0:1, n, replace = TRUE)
d <- rbinom(n, 1, 0.3 + 0.4 * z)
# Direct Z effect on Y for treated units only: clean exclusion violation
y <- rnorm(n, mean = d + 2 * d * z)

result_v <- iv_kitagawa(y, d, z, n_boot = 500, parallel = FALSE)
print(result_v)
#> 
#> ── Kitagawa (2015) ─────────────────────────────────────────────────────────────
#> Sample size: 1500
#> Statistic: 10.7, p-value: < 0.002
#> Verdict: reject IV validity at 0.05
```

The binding configuration tells you where the violation is largest:

``` r

result_v$binding
#> $z_low
#> [1] 0
#> 
#> $z_high
#> [1] 1
#> 
#> $direction
#> [1] "d = 1"
#> 
#> $y_lower
#> [1] -Inf
#> 
#> $y_upper
#> [1] 1.378483
```

`z_low` and `z_high` label the instrument levels ordered by first-stage
`E[D | Z]`. `d = 1` says the inequality involving treated units is the
violated one. `y_lower` and `y_upper` bound the outcome interval where
the violation is largest.

## Adding a covariate with Mourifié-Wan

If the instrument is only plausible for people with the same covariates,
[`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
is the wrong test, because it takes no covariates. Use
[`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
with the `x` argument, which takes one:

``` r

set.seed(3)
n <- 800
x <- rnorm(n)
z <- rbinom(n, 1, plogis(x))
d <- rbinom(n, 1, plogis(-0.5 + 0.8 * z + 0.5 * x))
y <- rnorm(n, mean = d + 0.3 * x)

result_mw <- iv_mw(y, d, z, x = x, n_boot = 200, parallel = FALSE)
print(result_mw)
#> 
#> ── Mourifie-Wan (2017) inequalities ────────────────────────────────────────────
#> Sample size: 800
#> Statistic: 2.47, p-value: 1
#> Verdict: cannot reject IV validity at 0.05
```

Here the instrument depends on `x`, so
[`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
could reject even though the instrument is valid given `x`.
[`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
compares rows with similar `x` and different `z`, and looks for
violations over intervals of `y` and ranges of `x`. Critical values come
from shuffling the instrument among rows with similar `x`. This differs
from the paper, which uses the bounds of Chernozhukov, Lee and Rosen
(2013): see
[`?iv_mw`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md).

## Running all applicable tests at once

[`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md)
takes a fitted
[`fixest::feols()`](https://lrberge.github.io/fixest/reference/feols.html)
or
[`ivreg::ivreg()`](https://zeileis.github.io/ivreg/reference/ivreg.html)
model, works out which tests apply (binary `D`, discrete `Z`, controls,
whether `Z` looks like a judge design) and runs them in turn. See
[`vignette("with-fixest")`](https://charlescoverdale.github.io/ivcheck/articles/with-fixest.md)
for more.

``` r

set.seed(1)
n <- 600
z <- sample(0:1, n, replace = TRUE)
d <- rbinom(n, 1, 0.3 + 0.4 * z)
y <- rnorm(n, mean = d)

m <- fixest::feols(y ~ 1 | d ~ z, data = data.frame(y, d, z))
iv_check(m, n_boot = 200)
#> 
#> ── IV validity diagnostic ──────────────────────────────────────────────────────
#> Kitagawa (2015): stat = 0.911, p = 1, pass
#> Overall: cannot reject IV validity at 0.05.
```

## Reading the verdict

[`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md)
gives an overall verdict based on the smallest p-value across the tests.
“Cannot reject” at 5% means that no test found enough evidence against
the assumptions taken together. It is not proof that the instrument is
valid: violations that cancel out between groups leave no trace in the
data. A rejection says that at least one assumption fails, not which
one. If the test for judges rejects, the effect of the treatment may
also differ between people while the instrument is valid.

## References

Imbens, G. W. and Angrist, J. D. (1994). Identification and Estimation
of Local Average Treatment Effects. *Econometrica* 62(2): 467-475.

Kitagawa, T. (2015). A Test for Instrument Validity. *Econometrica*
83(5): 2043-2063.

Mourifié, I. and Wan, Y. (2017). Testing Local Average Treatment Effect
Assumptions. *Review of Economics and Statistics* 99(2): 305-313.
