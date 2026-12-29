# Judge-fixed-effects designs

## The judge-IV design

A widely-used research design in law, labour, and public economics
instruments a binary treatment with the randomly-assigned identity of a
judge, caseworker, examiner, or police officer. Examples include the
effect of pretrial detention on defendants (Dobbie, Goldin and Yang
2018; Leslie and Pope 2017), of foster care on children (Doyle 2007),
and of disability insurance on work (Maestas, Mullen and Strand 2013).

The identifying assumption is that judges differ in their leniency but
the assignment is as-good-as-random, so `Pr(D = 1 | judge)` varies
across judges while `E[Y(0), Y(1), D(0), D(1) | judge]` does not. Under
monotonicity, comparing any two judges identifies a LATE for the people
whom one would treat and the other would not.

Frandsen, Lefgren, and Leslie (2023, *American Economic Review*) derive
a testable implication of this joint null: `E[Y | judge]` must be a
continuous function, with bounded slope, of `E[D | judge]`. When
complier effects are constant that function is linear, and
[`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
tests the linear form by default. Under sorting on gains (compliers of
lenient and strict judges gaining different amounts) the linear form can
reject a valid instrument; `basis_order = 2` or higher relaxes it.

## Setup

``` r

library(ivcheck)
```

## A valid judge-IV design

Simulate 20 judges with heterogeneous leniency. Under the valid-IV null,
`Y` depends on `D` only; judge identity affects `Y` only through its
effect on `D`.

``` r

set.seed(3)
K <- 20
n <- 3000
judge <- sample.int(K, n, replace = TRUE)
p_by_j <- seq(0.2, 0.7, length.out = K)
d <- rbinom(n, 1, p_by_j[judge])
y <- rnorm(n, mean = d)

r_valid <- iv_testjfe(y, d, judge, n_boot = 100, parallel = FALSE)
print(r_valid)
#> 
#> ── Frandsen-Lefgren-Leslie (2023) ──────────────────────────────────────────────
#> Sample size: 3000
#> Statistic: 18.9, p-value: 0.465
#> Verdict: cannot reject IV validity at 0.05
```

The null is not rejected. The line through the judges’ mean outcomes and
shares treated is close to the true one, which has intercept 0 and slope
1:

``` r

r_valid$coef
#>  intercept      slope 
#> 0.01113335 0.96613643
```

## A clear exclusion violation

Now suppose judge identity affects `Y` directly, beyond its effect on
`D`. This is an exclusion violation.

``` r

set.seed(2)
# Same first stage, but Y now depends on judge identity non-linearly
y_viol <- rnorm(n, mean = d + 1.5 * sin(judge * 0.5))

r_viol <- iv_testjfe(y_viol, d, judge, n_boot = 100, parallel = FALSE)
print(r_viol)
#> 
#> ── Frandsen-Lefgren-Leslie (2023) ──────────────────────────────────────────────
#> Sample size: 3000
#> Statistic: 373, p-value: 3.66e-63
#> Verdict: reject at 0.05. Either the instrument is not valid, or the effect
#> differs between people.
```

The test rejects emphatically. The direct judge effect on `Y` breaks the
straight line, and a statistic this large would almost never appear with
a valid instrument.

We know the reason here because we made the data. In real data there are
two: the instrument is not valid, or the treatment affects people
differently and strict judges treat other people than lenient ones do.

## What exactly is being tested

Under the FLL null with constant effects, the structural model is
`Y = alpha + beta * D + epsilon` with `E[epsilon | judge] = 0`.
Averaging both sides by judge:

    E[Y | J = j] = alpha + beta * E[D | J = j]

So `mu_j = alpha + beta * p_j` must hold for every judge `j`.
[`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md):

1.  Computes the per-judge means `mu_j` and propensities `p_j`.
2.  Takes a slope `beta`, and measures how far the points `(p_j, mu_j)`
    are from the best line with that slope: `sum(n_j * residual_j^2)`.
3.  Works out how large that sum would be by chance, from how much
    `y_i - beta * d_i` varies among the cases of each judge. This gives
    a p-value for that slope.
4.  Repeats steps 2 and 3 for every slope, and takes the largest
    p-value.
5.  Does the same with one variance for all judges, in case some judges
    have few surprises by chance, and reports the larger of the two
    p-values.

So it rejects only if no line fits. The Sargan test, which `fixest` and
`ivreg` print, is similar, but differs in two ways. Both can make it
reject a valid instrument.

It does not try every slope. It takes that of two-stage least squares,
which treats the shares `p_j` as known. They are estimates too. Suppose
judges differ little from each other, and the people who are treated
would have done worse anyway. Then that slope is pulled away from the
effect of the treatment, and the points look too far from the line. Take
100 judges with 50 cases each, who treat between 40 and 60 per cent:

``` r

sargan <- function(y, d, judge, courts = rep(1, length(y))) {
  controls <- if (length(unique(courts)) > 1) factor(courts) else NULL
  fit <- function(v, by) if (is.null(by)) rep(mean(v), length(v)) else ave(v, by)
  d_hat <- ave(d, judge)
  beta <- sum((d_hat - fit(d, controls)) * y) / sum((d_hat - fit(d, controls))^2)
  u <- y - beta * d
  u <- u - fit(u, controls)
  df <- length(unique(judge)) - max(length(unique(courts)), 1) - 1
  pchisq(sum(ave(u, judge)^2) / mean(u^2), df, lower.tail = FALSE)
}

set.seed(1)
judge_w <- rep(1:100, each = 50)
share <- seq(0.4, 0.6, length.out = 100)[judge_w]
p <- replicate(200, {
  worse_off <- rnorm(5000)
  d <- as.numeric(pnorm(-worse_off) < share)
  y <- 0.5 * d - 0.8 * worse_off + rnorm(5000, sd = 0.6)
  c(iv_testjfe = suppressWarnings(iv_testjfe(y, d, judge_w, n_boot = 0))$p_value,
    sargan = sargan(y, d, judge_w))
})
rowMeans(p < 0.05)
#> iv_testjfe     sargan 
#>       0.04       0.28
```

The instrument is valid in all 200 samples, so a test at the 5% level
should reject about 5% of them. Judges who differ this little also give
the test little to go by, and
[`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
says so in a warning, which is switched off here.

The other difference is in step 3. The Sargan test compares the sum with
a chi-squared distribution, which is right if the outcome varies as much
for one judge as for another. It does not if courts differ in how common
the outcome is. Take three large courts where 6 per cent of people
reoffend and two small ones where 40 per cent do:

``` r

set.seed(1)
court <- c(rep(1:3, each = 3), rep(4:5, each = 8))
judge_c <- rep(1:25, c(rep(400, 9), rep(75, 16)))
base <- c(0.06, 0.40)[1 + (court > 3)]
dummies <- model.matrix(~ factor(court[judge_c]))[, -1]
lenient <- 0.3 + ave(1:25, court, FUN = function(i) seq(0, 0.4, length.out = length(i)))

p <- replicate(200, {
  d <- rbinom(length(judge_c), 1, lenient[judge_c])
  y <- rbinom(length(judge_c), 1, base[judge_c] + 0.05 * d)
  c(iv_testjfe = iv_testjfe(y, d, judge_c, x = dummies, n_boot = 0)$p_value,
    sargan = sargan(y, d, judge_c, court[judge_c]))
})
rowMeans(p < 0.05)
#> iv_testjfe     sargan 
#>      0.055      0.535
```

This instrument is valid too.

## Inspecting the per-judge residuals

The `binding` slot identifies the judge with the largest absolute
residual, which is often a useful lead for investigating where the
violation originates:

``` r

r_viol$binding
#> $judge
#> [1] 9
#> 
#> $mu
#> [1] -0.9411807
#> 
#> $p
#> [1] 0.4064516
#> 
#> $residual
#> [1] -1.685969
```

For a fuller picture, plot each judge’s mean outcome (`mu_j`) against
the share of cases they treat (`p_j`), with the line of weighted least
squares:

``` r

judges <- sort(unique(judge))
p_j <- sapply(judges, function(j) mean(d[judge == j]))
mu_j_viol <- sapply(judges, function(j) mean(y_viol[judge == j]))
mu_j_valid <- sapply(judges, function(j) mean(y[judge == j]))

oldpar <- par(no.readonly = TRUE)
par(mfrow = c(1, 2), las = 1, bty = "l")
plot(p_j, mu_j_valid, pch = 19, main = "Valid design",
     xlab = "Share treated", ylab = "Mean outcome")
abline(r_valid$coef, col = "red")

plot(p_j, mu_j_viol, pch = 19, main = "Exclusion violation",
     xlab = "Share treated", ylab = "Mean outcome")
abline(r_viol$coef, col = "red")
```

![Two scatter plots of mean outcome against treatment rate, one point
for each judge. In the valid design the points lie close to a rising
line. With the exclusion violation they are scattered around
it.](figures/judge-designs-unnamed-chunk-9-1.png)

``` r

par(oldpar)
```

Under a valid design, the points lie close to the line. Under a
violation, they wander off it in a pattern related to the direct judge
effect.

## With covariates

If the design is only plausible conditional on some covariates
(e.g. case characteristics that correlate with judge assignment by
chance), pass them via `x`. The outcome, the treatment and the judge
dummies are all residualised on `x`:

``` r

set.seed(1)
K <- 15
n <- 2000
judge <- sample.int(K, n, replace = TRUE)
x_case <- rnorm(n)
p_by_j <- seq(0.2, 0.7, length.out = K)
d <- rbinom(n, 1, p_by_j[judge])
y <- rnorm(n, mean = d + 0.5 * x_case)

r_x <- iv_testjfe(y, d, judge, x = x_case,
                  n_boot = 100, parallel = FALSE)
print(r_x)
#> 
#> ── Frandsen-Lefgren-Leslie (2023) ──────────────────────────────────────────────
#> Sample size: 2000
#> Statistic: 19.5, p-value: 0.149
#> Verdict: cannot reject IV validity at 0.05
```

If cases are assigned at random only within courts, pass court dummies,
for example `x = model.matrix(~ factor(court))[, -1]`. Judges are then
compared within courts, and the degrees of freedom fall by the number of
courts less one.

## Caveats

Frandsen, Lefgren, and Leslie (2023) have a nonparametric test and, in
their online appendix, a semiparametric one. This is part of the second,
not all of it. It checks that the judges’ mean outcomes lie on a line
(or a curve, with `basis_order`), and leaves out their limit on how
steep that line can be. The Stata module `testjfe`, by Frandsen, has the
full test. Cases are treated as independent of each other. With two or
three cases per judge the test hardly ever rejects, so it finds little:
leave out judges with few cases, or pool them.

## References

Anderson, T. W. and Rubin, H. (1949). Estimation of the Parameters of a
Single Equation in a Complete System of Stochastic Equations. *The
Annals of Mathematical Statistics* 20(1): 46-63. The statistic at a
given slope, if variances are equal.

Box, G. E. P. (1954). Some Theorems on Quadratic Forms Applied in the
Study of Analysis of Variance Problems, I. Effect of Inequality of
Variance in the One-Way Classification. *The Annals of Mathematical
Statistics* 25(2): 290-302. The approximation in step 5.

Dobbie, W., Goldin, J. and Yang, C. S. (2018). The Effects of Pre-Trial
Detention on Conviction, Future Crime, and Employment: Evidence from
Randomly Assigned Judges. *American Economic Review* 108(2): 201-240.

Doyle, J. J. (2007). Child Protection and Child Outcomes: Measuring the
Effects of Foster Care. *American Economic Review* 97(5): 1583-1610.

Frandsen, B. R., Lefgren, L. J., and Leslie, E. C. (2023). Judging Judge
Fixed Effects. *American Economic Review* 113(1): 253-277.

Leslie, E. and Pope, N. G. (2017). The Unintended Impact of Pretrial
Detention on Case Outcomes: Evidence from New York City Arraignments.
*Journal of Law and Economics* 60(3): 529-557.

Maestas, N., Mullen, K. J. and Strand, A. (2013). Does Disability
Insurance Receipt Discourage Work? Using Examiner Assignment to Estimate
Causal Effects of SSDI Receipt. *American Economic Review* 103(5):
1797-1829.
