# ivcheck

[![CRAN
status](https://www.r-pkg.org/badges/version/ivcheck)](https://CRAN.R-project.org/package=ivcheck)
[![CRAN
downloads](https://cranlogs.r-pkg.org/badges/ivcheck)](https://CRAN.R-project.org/package=ivcheck)
[![Total
Downloads](https://cranlogs.r-pkg.org/badges/grand-total/ivcheck)](https://CRAN.R-project.org/package=ivcheck)
[![R-CMD-check](https://github.com/charlescoverdale/ivcheck/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/charlescoverdale/ivcheck/actions/workflows/R-CMD-check.yaml)
[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![License:
MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)

**This package is experimental.** The tests are based on published ones
but are not exact copies, and the one with a covariate uses the
package’s own statistic. Don’t rely on them alone.

Test whether your data contradict the assumptions behind an instrumental
variable, in R.

## What the package does

An instrumental variable, or instrument, is used to estimate the effect
of a treatment when people were not assigned to it at random. It is
something that makes some people more likely to get the treatment. Card
([1993](https://www.nber.org/papers/w4483)), for example, used growing
up near a college to estimate what education does for wages.

The estimate is only right if three assumptions hold:

- The instrument is as good as random. The people it affects are like
  the people it doesn’t
- It changes the outcome only through the treatment. This is the
  exclusion restriction
- It never makes anybody less likely to get the treatment. This is
  monotonicity

They can’t be proved, but they have consequences that can be checked. If
they hold, growing up near a college can only lower the share of men who
have no degree and earn between, say, USD 6 and 8 an hour. If the data
show a higher share, by more than chance would give, at least one of the
assumptions fails.

`ivcheck` has two tests of this kind for a yes-or-no treatment. They are
based on Kitagawa (2015) and Mourifié and Wan (2017), and take a fitted
model or vectors. A rejection doesn’t say which assumption fails. A pass
says only that the data did not contradict them.

## How is this different from what already exists?

Most papers that use an instrument defend it in words. There are several
R packages for instrumental variables, but they do other jobs.
[fixest](https://CRAN.R-project.org/package=fixest) and
[ivreg](https://CRAN.R-project.org/package=ivreg) estimate the effect.
[ivDiag](https://CRAN.R-project.org/package=ivDiag) and
[ivmodel](https://CRAN.R-project.org/package=ivmodel) deal with weak
instruments.

We built `ivcheck` to make testing the assumptions as quick as
estimating the effect. You fit the model as usual and pass it to one
function:

``` r

m <- fixest::feols(lwage ~ 1 | college ~ near_college, data = card1995)
iv_check(m)
```

Three packages on GitHub test the same assumptions:

|  | **ivcheck** | [**TestforInstrumentValidity**](https://github.com/CarrThomas/Kitagawa2015Codes) | [**LATEtest**](https://github.com/farbmacher/LATEtest) | [**ivtest**](https://github.com/martin-andresen/ivtest) |
|----|----|----|----|----|
| Method | Based on Kitagawa (2015) and Mourifié and Wan (2017) | Kitagawa’s test, in a package by Carr and Kitagawa | Causal forests | Machine learning, several conditions. Also a version of the Stata command that Mourifié and Wan used |
| Covariates | One, or several reduced to one | None | Many | Many |
| Input | A fitted `fixest` or `ivreg` model, or vectors | Vectors | A data frame | A formula |

If you have many covariates, use `LATEtest` or `ivtest`. If your data
are clustered, use `ivtest`: it allows for clusters, and by default
needs more than 100 of them.

## Installation

``` r

# The version this page describes
# install.packages("devtools")
devtools::install_github("charlescoverdale/ivcheck")

# The version on CRAN
install.packages("ivcheck")
```

The examples on this page need version 0.1.4, which is on GitHub.
Versions up to 0.1.3, the one on CRAN, rejected valid instruments far
too often, so rerun anything that used them. The [change
log](https://github.com/charlescoverdale/ivcheck/blob/main/NEWS.md) says
what changed.

## Examples

What does a college degree do for your wage? Card
([1993](https://www.nber.org/papers/w4483)) used growing up near a
four-year college as the instrument, for years of schooling. The package
has the Card data: 3,010 American men, with wages from 1976. Here the
treatment is a degree, yes or no.

### 1. Is growing up near a college a valid instrument?

``` r

library(fixest)
library(ivcheck)

m <- feols(lwage ~ 1 | college ~ near_college, data = card1995)
set.seed(1)
iv_check(m)
#> -- IV validity diagnostic ------------------------------------------------------
#> Kitagawa (2015): stat = 5.32, p < 0.001, reject
#> Overall: reject IV validity at 0.05.
```

No. In 1,000 random redraws of the data, chance never gave a violation
this large.

### 2. Where does it fail?

`iv_kitagawa(m)$binding` gives the group and the wage range with the
largest violation. It is among men without a degree, and you can see it
in a chart:

``` r

wage <- cut(exp(card1995$lwage) / 100, c(0, 2, 3, 4, 5, 6, 8, Inf), right = FALSE,
            labels = c("Under 2", "2 to 3", "3 to 4", "4 to 5", "5 to 6", "6 to 8", "8 or more"))
no_degree <- card1995$college == 0
share <- 100 * prop.table(table(card1995$near_college, wage, no_degree), 1)[, , "TRUE"]
```

![Bar chart. Of the men who grew up near a college, a larger share have
no degree and earn USD 5 an hour or more than of the men who did not. A
valid instrument rules that out.](reference/figures/README-card-1.png)

_(The code for the charts on this page is in [README.Rmd](https://github.com/charlescoverdale/ivcheck/blob/main/README.Rmd).)

With a valid instrument no blue bar could be taller than the grey bar
beside it, except by chance. Three are. Of the men who grew up near a
college, 41 per cent have no degree and earn USD 5 an hour or more,
against 32 per cent of the others. A college nearby cannot have done
that by sending them to college.

### 3. Is it valid once we allow for where people lived?

Men who grew up near a college more often lived in cities and outside
the South, where wages were higher. Card controlled for things like
these.
[`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
takes one covariate. With a binary instrument you can reduce several to
one: the probability of the instrument given all of them.

``` r

card1995$p_near <- fitted(glm(near_college ~ smsa + smsa66 + black + south + south66,
                              family = binomial, data = card1995))

m2 <- feols(lwage ~ p_near | college ~ near_college, data = card1995)
set.seed(1)
iv_mw(m2)
#> 
#> -- Mourifie-Wan (2017) inequalities --------------------------------------------
#> Sample size: 3010
#> Statistic: 3.16, p-value: 0.776
#> Verdict: cannot reject IV validity at 0.05
```

Now the test finds nothing wrong. Kitagawa reached the same two
conclusions with these data and covariates, by a different way of
allowing for them.

This does not prove that the instrument is valid. Once the covariates
are in, the instrument is weak, with a first-stage F statistic of 3.1.
The next example shows what else a pass can hide.

### 4. How big a problem could the test miss?

[`iv_power()`](https://charlescoverdale.github.io/ivcheck/reference/iv_power.md)
simulates data like yours, with a direct effect of the instrument on the
outcome built in, and counts how often the test finds it:

``` r

set.seed(1)
power <- with(card1995, iv_power(lwage, college, near_college, n_sims = 200,
                                 delta_grid = c(0, 0.25, 0.5, 0.75, 1)))
power
#>   delta power
#> 1  0.00 0.005
#> 2  0.25 0.005
#> 3  0.50 0.260
#> 4  0.75 0.930
#> 5  1.00 1.000
```

`delta` is the direct effect on men with a degree, in standard
deviations of the log wage. With 3,010 men, the test finds an effect of
one standard deviation every time, one of a half 26 per cent of the
time, and one of a quarter hardly ever. So the test catches large
failures, not small ones.

## Functions

### Tests

| Function | What it does |
|----|----|
| [`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md) | Picks the test that suits a fitted `fixest` or `ivreg` model, and runs it |
| [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md) | Kitagawa’s test, without covariates. Also takes treatments with more than two values, following [Sun (2023)](https://doi.org/10.1016/j.jeconom.2023.105523) |
| [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md) | Tests the inequalities of Mourifié and Wan, given one covariate |

### Planning and data

| Name | What it is |
|----|----|
| [`iv_power()`](https://charlescoverdale.github.io/ivcheck/reference/iv_power.md) | How often a test would find a violation of a given size in data like yours |
| `card1995` | Card’s data, as used by Kitagawa |

Results have [`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods.

### Good to know

- **A pass is not proof.** Violations that cancel out between groups
  leave no trace. Report the test beside your argument for the
  instrument, not in place of it.
- **Neither is an exact copy of the paper.**
  [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
  has Kitagawa’s statistic and his way of working out what chance would
  give, but looks at 50 cut points of the outcome at most, and finds out
  from the data which way the instrument pushes. If it pushes only
  weakly, that costs power.
  [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
  tests Mourifié and Wan’s inequalities with its own statistic, and
  without a covariate it runs Kitagawa’s test. The help pages say how
  and why.
- **False alarms are rare.** With valid instruments in simulated data, a
  test at the 5 per cent level rejected at most 5.8 per cent of the time
  for
  [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
  and 4.6 per cent for
  [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
  with a covariate. Very uneven survey weights that depend on the
  outcome are an exception: with them
  [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
  rejected up to 14 per cent of the time.
- **Small groups and weak instruments hide problems.** If few people
  have one of the instrument’s values, or it moves few of them, the
  tests miss a lot. Check with
  [`iv_power()`](https://charlescoverdale.github.io/ivcheck/reference/iv_power.md).
- **Instruments with many values.** Cut a continuous instrument into
  four or five bands first. The tests compare every pair of values, so
  with 20 or more they are slow, and find little if each value has few
  people. Above 50 they stop. They are not made for an instrument that
  is a large set of groups, such as which judge a case goes to.
- **Fixed effects.** The tests stop on a model that has them.
  [`?iv_mw`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
  says what to do instead.
- **Clusters and weights.** Rows are treated as independent, also when
  the model has clustered standard errors. Survey weights are used,
  except by
  [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
  with a covariate, which warns you. Very uneven weights that depend on
  the outcome can make a small sample fail too often.

A [working
paper](https://charlescoverdale.github.io/publications/ivcheck/) sets
out the methods and the simulations.

## Academic references

Please cite the paper behind the test you use, as well as the package.
`citation("ivcheck")` prints them all.

- Imbens, G. W. and Angrist, J. D. (1994). Identification and estimation
  of local average treatment effects. *Econometrica*, 62(2), 467-475.
  [doi:10.2307/2951620](https://doi.org/10.2307/2951620). What an
  instrument measures when people respond differently, and the
  assumptions it takes.
- Kitagawa, T. (2015). A test for instrument validity. *Econometrica*,
  83(5), 2043-2063.
  [doi:10.3982/ECTA11974](https://doi.org/10.3982/ECTA11974). The place
  to start on testing them.
- Mourifié, I. and Wan, Y. (2017). Testing local average treatment
  effect assumptions. *Review of Economics and Statistics*, 99(2),
  305-313.
  [doi:10.1162/REST_a_00622](https://doi.org/10.1162/REST_a_00622).
  Applies its test to three well-known instruments, Card’s among them.

## Related packages

| Package | What it does |
|----|----|
| [fixest](https://CRAN.R-project.org/package=fixest) | Fast instrumental variable estimates, with fixed effects |
| [ivDiag](https://CRAN.R-project.org/package=ivDiag) | Strength of the instrument, and confidence intervals that allow for a weak one |
| [mpshock](https://github.com/charlescoverdale/mpshock) | Monetary policy shocks, often used as instruments |
| [magentabook](https://github.com/charlescoverdale/magentabook) | Sample size and value for money in policy evaluation |

## Licence

The package is under the MIT licence. The `card1995` data come from the
National Longitudinal Survey of Young Men, through the
[wooldridge](https://CRAN.R-project.org/package=wooldridge) package.

Please report problems at [GitHub
Issues](https://github.com/charlescoverdale/ivcheck/issues).

## Keywords

instrumental variables, instrument validity, exclusion restriction,
monotonicity, LATE, local average treatment effect, causal inference,
Kitagawa test, econometrics, R package
