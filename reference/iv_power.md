# Monte Carlo power curve for IV-validity tests

Simulates data under a user-specified deviation from validity and
estimates the rejection probability of the chosen test at each deviation
size. Useful for sample-size planning and for benchmarking different
tests on the same design.

## Usage

``` r
iv_power(
  y,
  d,
  z,
  method = c("kitagawa", "mw"),
  alpha = 0.05,
  n_sims = 500,
  delta_grid = NULL,
  n_boot = 200,
  parallel = TRUE,
  ...
)
```

## Arguments

- y, d, z:

  Observed data used to anchor the DGP (sample size, cell counts,
  empirical first-stage).

- method:

  Which test to benchmark: `"kitagawa"` or `"mw"`. They are the same
  test here, because the simulated data have no covariate.

- alpha:

  Significance level.

- n_sims:

  Number of Monte Carlo simulations per deviation.

- delta_grid:

  Numeric vector of deviation sizes to evaluate. If `NULL`, defaults to
  `seq(0, 0.3, by = 0.05)`.

- n_boot:

  Number of bootstrap replications per simulation (for tests that use
  bootstrap). Default 200, which trades some Monte Carlo noise for
  tractable runtime.

- parallel:

  Logical. Run simulations in parallel on POSIX systems via
  [parallel::mclapply](https://rdrr.io/r/parallel/mclapply.html).
  Default `TRUE`.

- ...:

  Further arguments passed to the underlying test. A covariate `x` stops
  with an error: the simulated outcome and instrument would not depend
  on it, as they do in your data.

## Value

A data frame with columns `delta` (deviation size) and `power`
(estimated rejection probability at level `alpha`).

## Details

The deviation is a direct effect of the instrument on the outcome, which
breaks the exclusion restriction. `delta` is its size in standard
deviations of the outcome (within groups with the same treatment and
instrument), and `delta = 0` is a valid instrument. The instrument
shifts the outcome of treated people: by `delta` standard deviations
between its lowest and its highest value, and in proportion in between,
so the units of the instrument do not matter.

The simulator preserves the observed sample size, the number of
observations at each instrument value, the first-stage propensities, and
the average spread of the outcome.

## Examples

``` r
# \donttest{
# Headline power curve for a small-N design
set.seed(1)
n <- 300
z <- sample(0:1, n, replace = TRUE)
d <- rbinom(n, 1, 0.3 + 0.4 * z)
y <- rnorm(n, mean = d)
iv_power(y, d, z, method = "kitagawa", n_sims = 50, n_boot = 100,
         delta_grid = c(0, 1, 2))
#>   delta power
#> 1     0  0.00
#> 2     1  0.10
#> 3     2  0.96
# }
```
