# ivcheck

[![CRAN
status](https://www.r-pkg.org/badges/version/ivcheck)](https://CRAN.R-project.org/package=ivcheck)
[![CRAN
downloads](https://cranlogs.r-pkg.org/badges/ivcheck)](https://CRAN.R-project.org/package=ivcheck)
[![Total
Downloads](https://cranlogs.r-pkg.org/badges/grand-total/ivcheck)](https://CRAN.R-project.org/package=ivcheck)
[![R-CMD-check](https://github.com/charlescoverdale/ivcheck/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/charlescoverdale/ivcheck/actions/workflows/R-CMD-check.yaml)
[![License:
MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)

**ivcheck** tests whether your data contradict the assumptions behind an
instrumental variable.

## Is my instrument valid, and can the data tell me?

An instrument is something close to a coin toss that pushes some people
into a treatment: growing up near a college, or being assigned a strict
judge. It can reveal what the treatment does, but only if three things
hold:

- **It is as good as random.** The people it pushes are like the people
  it doesn’t
- **It works only through the treatment.** A nearby college raises your
  wage because you go there, and in no other way. This is the exclusion
  restriction
- **It never pushes anyone the wrong way.** Nobody skips college
  *because* there is one nearby. This is monotonicity

No test can prove these, so most papers defend them in words. But a test
can catch them failing. If all three hold, a nearby college can only
move men out of the group without a degree. So the share of men who have
no degree *and* earn, say, USD 6 to 8 an hour cannot be higher among
those who grew up near one. If it is, something is wrong with the
instrument.

The hard part is luck: with many wage ranges to compare, one will always
look bad by chance. Three papers work out how bad is too bad. Kitagawa
(2015) and Mourifié and Wan (2017) cover a yes-or-no treatment, and
Frandsen, Lefgren and Leslie (2023) cover judges. `ivcheck` has a test
from each, or based on it, that runs in R on the model you have already
fitted.

A rejection says that at least one assumption fails, not which one. With
judges it can also mean that the treatment helps some people more than
others. A pass says only that the data did not contradict the
assumptions.

## How is this different from what already exists?

``` r

# The model you already have
m <- fixest::feols(lwage ~ 1 | college ~ near_college, data = card1995)

# Is the instrument valid?
iv_check(m)
```

Other R packages for instrumental variables ask other questions.
[fixest](https://CRAN.R-project.org/package=fixest) and
[ivreg](https://CRAN.R-project.org/package=ivreg) estimate the effect.
With several instruments they also give the Sargan test, which asks
whether the instruments agree. The test for judges in `ivcheck` starts
from that, but stays reliable when judges differ little or the outcome
varies more for some judges than for others, and it names the judges who
do not fit. [ivDiag](https://CRAN.R-project.org/package=ivDiag) and
[ivmodel](https://CRAN.R-project.org/package=ivmodel) deal with weak
instruments, and with how far a small breach would move the answer.
Three packages on GitHub test the same assumptions as `ivcheck`:

|  | **ivcheck** | [**TestforInstrumentValidity**](https://github.com/CarrThomas/Kitagawa2015Codes) | [**LATEtest**](https://github.com/farbmacher/LATEtest) | [**ivtest**](https://github.com/martin-andresen/ivtest) |
|----|----|----|----|----|
| Method | Based on the three papers above | Kitagawa’s test, in a package by Carr and Kitagawa | Causal forests | Machine learning, several conditions. Also a version of the Stata command that Mourifié and Wan used |
| Covariates | One, or several reduced to one | None | Many | Many |
| A test made for judges | Yes | No | No | No |
| Input | A fitted `fixest` or `ivreg` model, or vectors | Vectors | A data frame | A formula |

If you have many covariates, use `LATEtest` or `ivtest`. If your data
are clustered, use `ivtest`: it allows for clusters, and by default
needs more than 100 of them.

## Installation

``` r

install.packages("ivcheck")

# Or install the development version from GitHub
# install.packages("devtools")
devtools::install_github("charlescoverdale/ivcheck")
```

This page describes version 0.1.4. Versions up to 0.1.3 rejected valid
instruments far too often, so rerun anything that used them. The [change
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
#> Overall: at least one test rejects IV validity at 0.05.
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

par(mar = c(4.5, 4.5, 2.5, 1), las = 1)
barplot(share, beside = TRUE, col = c("grey75", "#1f4e79"), border = NA, ylim = c(0, 25),
        xlab = "Hourly wage in 1976 (USD)", ylab = "Per cent of each group")
box(bty = "l")
legend("topleft", c("No college nearby", "Grew up near a college"), fill = c("grey75", "#1f4e79"),
       border = NA, bty = "n")
title("Men with no degree, by wage", adj = 0, font.main = 1)
```

![Bar chart. Of the men who grew up near a college, a larger share have
no degree and earn USD 5 an hour or more than of the men who did not. A
valid instrument rules that out.](reference/figures/README-card-1.png)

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

This is not a clean bill of health. Once the covariates are in, the
instrument is weak, with a first-stage F statistic of 3.1. The next
example shows what else a pass can hide.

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

### 5. What if the instrument is which judge you get?

When cases are assigned to judges at random, a strict judge is an
instrument for detention. If the instrument is valid, a judge’s average
outcome depends on the share of people detained and nothing else. Here
are 20 made-up judges. One of them, judge 7, also refers people to a
programme that cuts reoffending:

``` r

set.seed(1)
judge    <- sample(1:20, 6000, replace = TRUE)
detained <- rbinom(6000, 1, 0.2 + 0.03 * judge)
outcome  <- rnorm(6000, mean = 0.5 * detained - 0.4 * (judge == 7))

test <- iv_testjfe(outcome, detained, judge)
test
#> 
#> -- Frandsen-Lefgren-Leslie (2023) ----------------------------------------------
#> Sample size: 6000
#> Statistic: 69.2, p-value: 1.41e-07
#> Verdict: reject at 0.05. Either the instrument is not valid, or the effect
#> differs between people.

x <- tapply(detained, judge, mean)
y <- tapply(outcome, judge, mean)
par(mar = c(4.5, 4.5, 2.5, 1), las = 1, bty = "l")
plot(x, y, pch = 19, col = ifelse(names(x) == "7", "#c0504d", "#1f4e79"),
     xlim = c(0.2, 0.9), ylim = c(-0.3, 0.6), xaxs = "i", yaxs = "i",
     xlab = "Share of cases detained", ylab = "Mean reoffending score")
abline(test$coef, col = "grey50")
text(x[["7"]], y[["7"]], "Judge 7", pos = 4, col = "#c0504d")
title("One point for each judge", adj = 0, font.main = 1)
```

![Scatter chart of 20 judges. Mean outcome rises in a line with the
share of people detained, except for judge 7, who is far below the
line.](reference/figures/README-judges-1.png)

The test rejects, and the chart shows who is behind it.
`test$worst_pair` names the pair of judges that fits worst. We know that
judge 7 is the problem here because we made the data. In real data a
point off the line can also mean that detention does more harm to some
people than to others.

## Functions

### Tests

| Function | What it does |
|----|----|
| [`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md) | Runs every test that suits a fitted `fixest` or `ivreg` model |
| [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md) | Kitagawa’s test, without covariates. Also takes treatments with more than two values, following [Sun (2023)](https://doi.org/10.1016/j.jeconom.2023.105523) |
| [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md) | Tests the inequalities of Mourifié and Wan, given one covariate |
| [`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md) | A test for judges and other groups, based on Frandsen, Lefgren and Leslie |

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
- **None is an exact copy of the paper.**
  [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
  has Kitagawa’s statistic and his way of working out what chance would
  give, but looks at 50 cut points of the outcome at most, and finds out
  from the data which way the instrument pushes. If it pushes only
  weakly, that costs power.
  [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
  tests Mourifié and Wan’s inequalities with its own statistic, and
  without a covariate it runs Kitagawa’s test.
  [`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
  checks that the average outcomes of the judges lie on a line, which is
  part of a test in the online appendix of Frandsen, Lefgren and Leslie.
  The help pages say how and why.
- **False alarms are rare.** With valid instruments in simulated data, a
  test at the 5 per cent level rejected at most 5.8 per cent of the time
  for
  [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
  and 4.6 per cent for
  [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
  with a covariate. For
  [`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
  it was at most 5.7 per cent, also where judges differ little, or where
  the outcome is rare in large courts and common in small ones. The
  Sargan test reached 26 and 51 per cent there.
- **With judges, the effect must be the same for everybody.** If strict
  judges detain people who are harmed more, a valid instrument can be
  rejected. `basis_order = 2` in
  [`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
  relaxes this.
- **Small groups and weak instruments hide problems.** If few people
  have one of the instrument’s values, or it moves few of them, the
  tests miss a lot. So does the test for judges if there are only three
  to five of them.
  [`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
  warns you if judges are too alike or have too few cases, or if the
  answer depends on outcomes that vary much less for some judges than
  for others. For the other two, check with
  [`iv_power()`](https://charlescoverdale.github.io/ivcheck/reference/iv_power.md).
- **Continuous instruments.** Cut them into four or five bands first.
  With 20 judges or more, use
  [`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md).
- **Fixed effects.** The tests stop on a model that has them.
  [`?iv_mw`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
  and
  [`?iv_testjfe`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
  say what to do instead.
- **Clusters and weights.** Rows are treated as independent, also when
  the model has clustered standard errors. Survey weights are used,
  except by
  [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
  with a covariate, which warns you.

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
- Frandsen, B. R., Lefgren, L. J. and Leslie, E. C. (2023). Judging
  judge fixed effects. *American Economic Review*, 113(1), 253-277.
  [doi:10.1257/aer.20201860](https://doi.org/10.1257/aer.20201860). The
  test for judges, and what can still be learnt when it fails.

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
judge fixed effects, Kitagawa test, econometrics, R package
