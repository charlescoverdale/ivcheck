# Judge-fixed-effects designs

## The judge-IV design

A widely-used research design in law, labour, and public economics
instruments a binary treatment with the randomly-assigned identity of a
judge, caseworker, examiner, or police officer. Examples include the
effect of pretrial detention on defendant outcomes (Dobbie-Goldin-Yang
2018, Leslie-Pope 2017), the effect of foster care on child outcomes
(Doyle 2007), and the effect of disability insurance receipt on labour
supply (Maestas-Mullen-Strand 2013).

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
#> Statistic: 18.9, p-value: 0.399
#> Verdict: cannot reject IV validity at 0.05
```

The null is not rejected. The fitted slope and intercept of `mu_j` on
`p_j` are close to their population values (1 and 0 under this DGP).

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
#> Statistic: 2787, p-value: < 2.22e-16
#> Verdict: reject IV validity at 0.05
```

The test rejects emphatically. The direct judge effect on `Y` breaks the
linearity implication and the chi-squared-with-`K-2`-df asymptotic
distribution says the observed statistic is extremely unlikely under the
null.

## What exactly is being tested

Under the FLL null with constant effects, the structural model is
`Y = alpha + beta * D + epsilon` with `E[epsilon | judge] = 0`.
Averaging both sides by judge:

    E[Y | J = j] = alpha + beta * E[D | J = j]

So `mu_j = alpha + beta * p_j` must hold for every judge `j`.
[`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md):

1.  Computes the per-judge means `mu_j` and propensities `p_j`.
2.  Fits a weighted-LS regression of `mu_j` on `p_j` with weights equal
    to each judge’s sample size.
3.  Estimates the pooled within-judge variance of the structural
    residuals `u_i = y_i - alpha_hat - beta_hat * d_i`.
4.  Computes `T_n = sum(n_j * residual_j^2) / sigma^2_hat` and compares
    to `chi^2_{K - 2}`.

The Monte Carlo simulations in our test suite confirm that the empirical
null distribution matches `chi^2_{K - 2}` closely (mean, variance, and
95th percentile all within Monte Carlo error).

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
the share of cases they treat (`p_j`), with the fitted line:

``` r

judges <- sort(unique(judge))
n_j <- sapply(judges, function(j) sum(judge == j))
p_j <- sapply(judges, function(j) mean(d[judge == j]))
mu_j_viol <- sapply(judges, function(j) mean(y_viol[judge == j]))
mu_j_valid <- sapply(judges, function(j) mean(y[judge == j]))

oldpar <- par(no.readonly = TRUE)
par(mfrow = c(1, 2), las = 1)
plot(p_j, mu_j_valid, pch = 19, main = "Valid design",
     xlab = "Share treated", ylab = "Mean outcome")
abline(lm(mu_j_valid ~ p_j, weights = n_j), col = "red")

plot(p_j, mu_j_viol, pch = 19, main = "Exclusion violation",
     xlab = "Share treated", ylab = "Mean outcome")
abline(lm(mu_j_viol ~ p_j, weights = n_j), col = "red")
```

![Two scatter plots of mean outcome against treatment rate, one point
for each judge. In the valid design the points lie close to a rising
line. With the exclusion violation they are scattered around
it.](figures/judge-designs-unnamed-chunk-6-1.png)

``` r

par(oldpar)
```

Under a valid design, the points lie on the line. Under a violation,
they wander off it in a pattern related to the direct judge effect.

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
#> Statistic: 19.5, p-value: 0.108
#> Verdict: cannot reject IV validity at 0.05
```

If cases are assigned at random only within courts, pass court dummies,
for example `x = model.matrix(~ factor(court))[, -1]`. Judges are then
compared within courts, and the degrees of freedom fall by the number of
courts less one.

## Caveats

This is a simplified implementation: it tests the linearity
*implication* of the FLL null but not the full restricted-LS formulation
of Frandsen, Lefgren, and Leslie (2023). The Stata `testjfe` module
(Frandsen, BYU, 2020) implements the full published test. Treat
[`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
as a check of a necessary condition, and run the Stata module if you
need the full test.

## References

Frandsen, B. R., Lefgren, L. J., and Leslie, E. C. (2023). Judging Judge
Fixed Effects. *American Economic Review* 113(1): 253-277.
