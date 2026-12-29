# Run the IV-validity test that suits a fitted model

Works out from the fitted instrumental variable model which test
applies, and runs it. If neither does, it stops and says why.

## Usage

``` r
iv_check(model, tests = "all", alpha = 0.05, n_boot = 1000, ...)
```

## Arguments

- model:

  A fitted IV model from
  [fixest::feols](https://lrberge.github.io/fixest/reference/feols.html)
  or
  [`ivreg::ivreg()`](https://zeileis.github.io/ivreg/reference/ivreg.html).

- tests:

  `"all"` (the default) for whichever test applies, or the names of the
  tests to consider: `"kitagawa"`, `"mw"` or both.

- alpha:

  Significance level for the verdict. Default 0.05.

- n_boot:

  Number of bootstrap replications. Default 1000.

- ...:

  Further arguments, passed to the test if it has them.

## Value

An object of class `iv_check` containing a data frame with one row per
test (test name, statistic, p-value, verdict) plus an overall verdict
string.

## Details

Both tests need a binary treatment and one instrument with 2 to 50
values.

- Without covariates, it runs Kitagawa's (2015) test:
  [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md).

- With one covariate, it runs
  [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md),
  which tests the inequalities of Mourifie and Wan (2017). Without a
  covariate that would be Kitagawa's test again.

- With several covariates, neither runs. See "Several covariates" in
  [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md).

- A model with fixed effects stops too. See "Fixed effects" in
  [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md).

**Instruments with many values.** The tests compare every pair of
values, so they find little when each value has few cases. There is a
message if the instrument has 20 values or more. With more than 50,
neither test runs. Cut a continuous instrument into four or five bands.
If the values are groups of people, such as the judges a case can go to,
this package has no test made for that.

## Examples

``` r
# \donttest{
if (requireNamespace("fixest", quietly = TRUE)) {
  set.seed(1)
  n <- 500
  df <- data.frame(
    z = sample(0:1, n, replace = TRUE),
    x = rnorm(n)
  )
  df$d <- rbinom(n, 1, 0.3 + 0.4 * df$z)
  df$y <- rnorm(n, mean = df$d + 0.5 * df$x)
  m <- fixest::feols(y ~ x | d ~ z, data = df)
  iv_check(m, n_boot = 200)
}
#> ℹ Kitagawa test skipped: fitted model has exogenous controls and
#>   `iv_kitagawa()` is unconditional.
#> ℹ The conditional Mourifie-Wan test is the right object here.
#> 
#> ── IV validity diagnostic ──────────────────────────────────────────────────────
#> Mourifie-Wan (2017) inequalities: stat = 2.4, p = 1, pass
#> Overall: cannot reject IV validity at 0.05.
# }
```
