#' Monte Carlo power curve for IV-validity tests
#'
#' Simulates data under a user-specified deviation from validity and
#' estimates the rejection probability of the chosen test at each
#' deviation size. Useful for sample-size planning and for benchmarking
#' different tests on the same design.
#'
#' The deviation is a direct effect of the instrument on the outcome, which
#' breaks the exclusion restriction. `delta` is its size in standard
#' deviations of the outcome (within groups with the same treatment and
#' instrument), and `delta = 0` is a valid instrument. The instrument shifts the
#' outcome of treated people: by `delta` standard deviations between its lowest
#' and its highest value, and in proportion in between, so the units of the
#' instrument do not matter.
#'
#' The simulator preserves the observed sample size, the number of
#' observations at each instrument value, the first-stage propensities,
#' and the average spread of the outcome.
#'
#' @param y,d,z Observed data used to anchor the DGP (sample size, cell
#'   counts, empirical first-stage).
#' @param method Which test to benchmark: `"kitagawa"` or `"mw"`. They are the
#'   same test here, because the simulated data have no covariate.
#' @param alpha Significance level.
#' @param n_sims Number of Monte Carlo simulations per deviation.
#' @param delta_grid Numeric vector of deviation sizes to evaluate.
#'   If `NULL`, defaults to `seq(0, 0.3, by = 0.05)`.
#' @param n_boot Number of bootstrap replications per simulation (for
#'   tests that use bootstrap). Default 200, which trades some Monte
#'   Carlo noise for tractable runtime.
#' @param parallel Logical. Run simulations in parallel on POSIX systems
#'   via [parallel::mclapply]. Default `TRUE`.
#' @param ... Further arguments passed to the underlying test. A covariate `x`
#'   stops with an error: the simulated outcome and instrument would not depend on
#'   it, as they do in your data.
#'
#' @return A data frame with columns `delta` (deviation size) and
#'   `power` (estimated rejection probability at level `alpha`).
#'
#' @examples
#' \donttest{
#' # Headline power curve for a small-N design
#' set.seed(1)
#' n <- 300
#' z <- sample(0:1, n, replace = TRUE)
#' d <- rbinom(n, 1, 0.3 + 0.4 * z)
#' y <- rnorm(n, mean = d)
#' iv_power(y, d, z, method = "kitagawa", n_sims = 50, n_boot = 100,
#'          delta_grid = c(0, 1, 2))
#' }
#'
#' @export
iv_power <- function(y, d, z, method = c("kitagawa", "mw"),
                     alpha = 0.05, n_sims = 500, delta_grid = NULL,
                     n_boot = 200, parallel = TRUE, ...) {
  method <- match.arg(method)
  if ("x" %in% ...names()) {
    cli::cli_abort(c(
      "{.fn iv_power} cannot simulate a test given a covariate.",
      i = "The simulated outcome and instrument would not depend on {.arg x}, so the power would not be that of your data."
    ))
  }
  validate_numeric(y, "y")
  d_num <- validate_binary(d, "d")
  z_num <- validate_discrete(z, "z")
  n <- check_lengths(y, d_num, z_num)
  check_settings(n_boot, alpha)
  check_number(n_sims, "n_sims", lower = 1, whole = TRUE)
  if (is.null(delta_grid)) {
    delta_grid <- seq(0, 0.3, by = 0.05)
  }

  # DGP anchored to observed data:
  #   - Sample size n and the size of each instrument cell kept fixed.
  #   - Treatment probability at each instrument value as observed.
  #   - Outcome scale sigma estimated from within-(D, Z) variance of y.
  #   - Violation: a direct effect of Z on Y (see the help page).
  z_vals <- sort(unique(z_num))
  K_z <- length(z_vals)
  p_by_z <- vapply(z_vals, function(zv) mean(d_num[z_num == zv]), numeric(1))
  mu_by_d <- vapply(c(0, 1), function(dv) mean(y[d_num == dv], na.rm = TRUE),
                    numeric(1))
  cells <- expand.grid(d = c(0, 1), z = z_vals)
  sds <- vapply(seq_len(nrow(cells)), function(i) {
    idx <- which(d_num == cells$d[i] & z_num == cells$z[i])
    if (length(idx) < 2L) return(NA_real_)
    stats::sd(y[idx])
  }, numeric(1))
  sigma_hat <- mean(sds, na.rm = TRUE)
  if (!is.finite(sigma_hat) || sigma_hat <= 0) sigma_hat <- stats::sd(y)

  test_fn <- switch(method,
    kitagawa = function(ys, ds, zs) iv_kitagawa(ys, ds, zs, n_boot = n_boot,
                                                alpha = alpha,
                                                parallel = FALSE, ...)$p_value,
    mw       = function(ys, ds, zs) iv_mw(ys, ds, zs, n_boot = n_boot,
                                          alpha = alpha,
                                          parallel = FALSE, ...)$p_value
  )

  from_low <- (z_vals - z_vals[1L]) / (z_vals[K_z] - z_vals[1L])

  simulate_one <- function(delta) {
    # Shuffled, not redrawn, so every cell keeps its observed size.
    zs <- sample(z_num)
    cell <- match(zs, z_vals)
    ds <- stats::rbinom(n, 1, p_by_z[cell])
    # Treated people only: that is the direction the Kitagawa inequality for
    # d = 1 looks at.
    ys <- mu_by_d[ds + 1L] + delta * sigma_hat * ds * from_low[cell] +
      stats::rnorm(n, 0, sigma_hat)
    # iv_power() has said this once already
    suppressWarnings(test_fn(ys, ds, zs), classes = "ivcheck_few_draws")
  }

  run_delta <- function(delta) {
    ps <- par_lapply(seq_len(n_sims), function(s) simulate_one(delta), parallel)
    mean(unlist(ps) < alpha, na.rm = TRUE)
  }

  power <- vapply(delta_grid, run_delta, numeric(1))
  data.frame(delta = delta_grid, power = power)
}
