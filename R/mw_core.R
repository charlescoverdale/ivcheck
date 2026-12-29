# iv_mw() with a covariate: the inequalities compared between rows with similar
# values of x, and critical values from shuffling the instrument among them.
# Not exported.

# Mourifie-Wan inequalities given one covariate x. For every pair of
# instrument cells (lo, hi), every x and every set A of outcomes,
#   P(Y in A, D = 1 | x, lo) <= P(Y in A, D = 1 | x, hi) and
#   P(Y in A, D = 0 | x, hi) <= P(Y in A, D = 0 | x, lo).
#
# Statistic. Rows are sorted by x and cut into strata of at least five
# neighbours, with rows that share a value of x kept together. Take an event
# B = {Y in A(x), D = d}. In stratum k, with n_k rows of which n_1k are in
# `hi`,
#   S_k(B) = sum_{i in k} (n_1k / n_k - 1{i in hi}) 1{B_i}
#          = n_0k n_1k / n_k * (share of B in lo - share of B in hi).
# For d = 1 each S_k(B) has mean zero or less under the null, and for d = 0
# zero or more, whatever the shape in x of the outcome, the treatment or the
# instrument. They are added up over strata in a window of x: all of them,
# then overlapping halves, quarters and eighths. The statistic is the largest
# violation over events and windows, divided by its standard deviation when the
# instrument is shuffled within strata,
#   var(S_k) = n_0k n_1k / n_k * m_k (n_k - m_k) / (n_k (n_k - 1)),
# with m_k the rows of k in B. This is the Cochran-Mantel-Haenszel comparison
# of two cells for each event and window. The variance has a floor: that of an
# indicator with standard deviation `se_floor`, as xi in Kitagawa (2015)
# equation 2.1.
#
# This is not the procedure of Mourifie and Wan, who use the intersection
# bounds of Chernozhukov, Lee and Rosen (2013). Averaging a conditional
# inequality over windows of x follows Andrews and Shi (2013).
#
# Sets that follow x. A(x) = {y : y - g(x) in (a, b]}, for all a < b on a grid,
# with g a smoothing spline of Y on x among the rows with that D. If the
# outcome moves with x, a fixed interval holds different parts of its
# distribution at different x, and a violation is spread over many of them. An
# outcome with three values or fewer cannot move like that, so g = 0. That had
# more power in simulations, and less from four values on.
#
# Why the test is valid.
#
# (a) The sets depend on the data only through (Y, D, x) of the rows compared,
#     and never on which cell a row is in. Given (Y, D, x), a row with D = 1 is
#     in `hi` with probability
#       e(x) f_hi(y, 1 | x) / {(1 - e(x)) f_lo(y, 1 | x) + e(x) f_hi(y, 1 | x)},
#     which is at least e(x) if f_hi >= f_lo, the null for d = 1. So the
#     mean of S_k(B) keeps its sign for any set that is chosen this way.
# (b) On the boundary of the null, (Y, D) is independent of the instrument
#     given x. Rows of a stratum that share a value of x are then
#     exchangeable, so shuffling the instrument among them gives the exact
#     distribution of the statistic in samples of any size (if adaptive = FALSE:
#     otherwise the data also decide which cells count). With a continuous
#     x the rows of a stratum have slightly different values. The error is the
#     covariance, within five neighbours, of e(x) and P(B | x). It falls with
#     the distance between neighbours, and the smoothest and steepest designs
#     in data-raw/size-study/04_mw_size.R show none. Strata of ten or fifteen
#     did show it, at n = 200, when the instrument and the outcome both went
#     up and down with x six times.
# (c) Away from the boundary, some inequalities are slack. For those that bind,
#     f_lo = f_hi on the event, so the shuffled statistic has the same mean and
#     variance as the observed one. The slack ones only make the shuffled
#     supremum larger. `adaptive` leaves out of the draws the inequalities
#     whose observed value is below -kappa_n = -sqrt(log(log(n))), following
#     Andrews and Soares (2010).
# (d) More than two instrument values, and the direction of the first stage: as
#     in notes (a) and (d) of kitagawa_core.R, pair by pair.

#' @noRd
mw_core_test <- function(y, d_num, z_num, x, n_boot, parallel,
                         y_grid_size = 50L, adaptive = TRUE,
                         se_floor = 0.15, neighbours = 5L, z_labels = NULL) {
  n <- length(y)
  z_levels <- sort(unique(z_num))
  first_stage <- vapply(z_levels, function(k) mean(d_num[z_num == k]), numeric(1))
  z_levels <- z_levels[order(first_stage)]
  z_label <- function(k) if (is.null(z_labels)) z_levels[k] else z_labels[z_levels[k]]
  cell <- match(z_num, z_levels)
  n_cells <- length(z_levels)
  size <- tabulate(cell, n_cells)
  if (min(size) < 30L) {
    cli::cli_warn(c(
      "Smallest Z cell has {min(size)} observations (< 30).",
      i = "The test has little power at this cell size, so a non-rejection says little."
    ))
  }
  kappa_n <- if (adaptive) sqrt(log(log(max(n, 3)))) else Inf

  pairs <- which(upper.tri(diag(n_cells)), arr.ind = TRUE)
  setups <- lapply(seq_len(nrow(pairs)), function(j) {
    rows <- which(cell %in% pairs[j, ])
    mw_setup(y[rows], d_num[rows], cell[rows] == pairs[[j, 2L]], x[rows],
             y_grid_size, se_floor, neighbours)
  })
  # Rows with no row from the other cell near them say nothing.
  compared <- vapply(setups, `[[`, numeric(1), "compared")
  if (max(compared) == 0) {
    cli::cli_abort(c(
      "No rows with similar {.arg x} have different values of {.arg z}.",
      i = "The instrument is a function of {.arg x}, so it cannot be tested given {.arg x}."
    ))
  }
  if (min(compared) < 30 && min(size) >= 30L) {
    cli::cli_warn(c(
      "Only {min(compared)} rows of a Z cell have a row from the other cell with similar {.arg x}.",
      i = "The test has little power, so a non-rejection says little."
    ))
  }

  runs <- lapply(setups, function(s) {
    xi <- s$xi(s$is_hi)
    # Forward: `lo` has the smaller first stage. Backward: `hi` has.
    forward <- xi >= -kappa_n
    backward <- xi <= kappa_n
    boot <- par_lapply(seq_len(n_boot), function(b) {
      draw <- s$xi(s$is_hi[order(s$stratum, stats::runif(length(s$is_hi)))])
      c(max(0, draw[forward]), max(0, -draw[backward]))
    }, parallel && n_boot >= 100L)
    boot <- matrix(as.numeric(unlist(boot)), ncol = 2L, byrow = TRUE)
    obs <- cbind(max(0, xi), max(0, -xi))
    p <- boot_p(boot, obs)
    reversed <- isTRUE(p[2L] > p[1L])
    list(xi = if (reversed) -xi else xi, reversed = reversed,
         statistic = obs[[1L + reversed]], boot = boot[, 1L + reversed])
  })

  boot_stats <- do.call(pmax, lapply(runs, `[[`, "boot"))
  by_pair <- vapply(runs, `[[`, numeric(1), "statistic")
  statistic <- max(by_pair)
  binding <- NULL
  if (statistic > 0) {
    j <- which.max(by_pair)
    cells <- pairs[j, ]
    if (runs[[j]]$reversed) cells <- rev(cells)
    binding <- c(
      list(z_low = z_label(cells[[1L]]), z_high = z_label(cells[[2L]])),
      setups[[j]]$describe(which.max(runs[[j]]$xi))
    )
  }
  list(
    statistic = statistic,
    p_value = boot_p(matrix(boot_stats), matrix(statistic)),
    boot_stats = boot_stats,
    binding = binding,
    reversed = any(vapply(runs, `[[`, logical(1), "reversed")),
    n = n,
    kappa_n = kappa_n
  )
}

# Everything about one pair of cells that stays the same when the instrument is
# shuffled. xi(is_hi) gives the statistic of every event and window as a vector,
# with intervals running fastest, then treatment, then windows. Positive values
# violate the inequalities if `hi` has the larger first stage.
mw_setup <- function(y, d, is_hi, x, y_grid_size, se_floor, neighbours) {
  # Sorted by x, so that strata are runs of rows
  o <- order(x, y, d)
  y <- y[o]
  d <- d[o]
  is_hi <- is_hi[o]
  x <- x[o]
  n <- length(y)
  fit <- mw_centre(y, d, x)
  residual <- y - fit[cbind(seq_len(n), d + 1L)]
  cuts <- symmetric_cuts(residual, y_grid_size)
  n_bins <- length(cuts) + 1L
  bin <- findInterval(residual, cuts, left.open = TRUE) + 1L

  stratum <- mw_strata(x, neighbours)
  n_k <- tabulate(stratum)
  n_1k <- tabulate(stratum[is_hi], length(n_k))
  weight <- n_1k * (n_k - n_1k) / n_k
  block <- mw_blocks(n_k)
  n_blocks <- max(block)
  windows <- mw_windows(n_blocks)
  inside <- t(apply(windows, 1L, function(w) seq_len(n_blocks) >= w[1L] & seq_len(n_blocks) <= w[2L]))
  inside <- matrix(as.numeric(inside), n_blocks, nrow(windows), byrow = TRUE)

  # Sums over rows by bin, treatment and block. Adding up over bins then gives
  # any interval as the difference of two cumulative sums.
  category <- bin + n_bins * d + 2L * n_bins * (block[stratum] - 1L)
  n_category <- 2L * n_bins * n_blocks
  expected <- sum_by((n_1k / n_k)[stratum], category, n_category)
  ends <- which(upper.tri(diag(n_bins + 1L)), arr.ind = TRUE)  # from node 1 = -Inf
  start <- rep(n_bins * (seq_len(2L * nrow(windows)) - 1L), each = nrow(ends))
  lower <- ends[, 1L] + start
  upper <- ends[, 2L] + start

  # Variance of each sum over a block, by interval and treatment
  v <- weight / (n_k * pmax(n_k - 1, 1))
  variance <- array(0, c(nrow(ends), 2L, n_blocks))
  for (level in 0:1) {
    i <- d == level
    count <- matrix(tabulate(stratum[i] + length(n_k) * bin[i], length(n_k) * (n_bins + 1L)),
                    length(n_k))  # column 1 is empty: no rows at or below -Inf
    for (g in seq_len(n_bins)) count[, g + 1L] <- count[, g + 1L] + count[, g]
    for (b in seq_len(n_blocks)) {
      k <- which(block == b)
      m <- count[k, , drop = FALSE]
      linear <- colSums(m * (v[k] * n_k[k]))
      square <- crossprod(m * v[k], m)
      variance[, level + 1L, b] <- (linear - diag(square))[ends[, 2L]] -
        (linear + diag(square))[ends[, 1L]] + 2 * square[ends]
    }
  }
  floor_v <- se_floor^2 * as.numeric(rowsum(weight, block)[, 1L] %*% inside)
  variance <- matrix(variance, ncol = n_blocks) %*% inside
  variance <- pmax(variance, rep(floor_v, each = nrow(variance)))
  sign <- rep(rep(c(-1, 1), each = nrow(ends)), nrow(windows))
  scale <- ifelse(variance > 0, sign / sqrt(variance), 0)

  xi <- function(is_hi) {
    s <- matrix(expected - tabulate(category[is_hi], n_category), ncol = n_blocks) %*% inside
    total <- c(0, cumsum(s))
    (total[upper] - total[lower]) * scale
  }
  describe <- function(position) {
    at <- arrayInd(position, c(nrow(ends), 2L, nrow(windows)))
    rows <- which(block[stratum] >= windows[at[3L], 1L] & block[stratum] <= windows[at[3L], 2L])
    middle <- rows[(length(rows) + 1L) %/% 2L]
    edge <- fit[[middle, at[2L]]] + c(-Inf, cuts, Inf)[ends[at[1L], ]]
    list(d = at[2L] - 1L, x = x[middle], x_lower = x[rows[1L]], x_upper = x[rows[length(rows)]],
         y = edge[2L], y_lower = edge[1L], y_upper = edge[2L])
  }
  mixed <- weight[stratum] > 0
  list(xi = xi, is_hi = is_hi, stratum = stratum, describe = describe,
       compared = min(sum(mixed & is_hi), sum(mixed & !is_hi)))
}

# The centre of the sets at each row, for D = 0 and D = 1: a smoothing spline of
# y on x among the rows with that treatment, never using the instrument. The mean
# for each value if x has fewer than four. Zero if y has three values or fewer.
mw_centre <- function(y, d, x) {
  out <- matrix(0, length(y), 2L)
  if (length(unique(y)) <= 3L) return(out)
  for (level in 0:1) {
    i <- which(d == level)
    if (length(i) == 0L) next
    values <- unique(x[i])
    fit <- if (length(values) >= 4L) {
      tryCatch(stats::smooth.spline(x[i], y[i], tol = 1e-6 * diff(range(values))),
               error = function(e) NULL)
    }
    out[, level + 1L] <- if (!is.null(fit)) {
      stats::predict(fit, x)$y
    } else if (length(values) < 4L) {
      means <- tapply(y[i], match(x[i], values), mean)
      nearest <- vapply(x, function(v) which.min(abs(values - v)), integer(1))
      as.numeric(means[nearest])
    } else {
      mean(y[i])
    }
  }
  out
}

# Runs of at least m rows of sorted x, never splitting rows that share a value.
# A short run at the end joins the one before.
mw_strata <- function(x, m) {
  n <- length(x)
  last <- which(c(x[-1L] != x[-n], TRUE))  # where each value of x ends
  ends <- integer(0)
  from <- 0L
  for (e in last) {
    if (e - from >= m) {
      ends <- c(ends, e)
      from <- e
    }
  }
  if (length(ends) == 0L) return(rep(1L, n))
  ends[length(ends)] <- n
  rep(seq_along(ends), diff(c(0L, ends)))
}

# Strata grouped into up to eight blocks with about the same number of rows, at
# least 20 on average. A stratum is its own block if there are eight or fewer.
mw_blocks <- function(n_k) {
  if (length(n_k) <= 8L) return(seq_along(n_k))
  n <- sum(n_k)
  n_blocks <- 8L
  while (n_blocks > 1L && n / n_blocks < 20) n_blocks <- n_blocks %/% 2L
  block <- pmin(n_blocks, ceiling((cumsum(n_k) - n_k / 2) / n * n_blocks))
  match(block, unique(block))
}

# First and last block of each window: all of them, then halves, quarters and
# so on, each overlapping the next by half.
mw_windows <- function(n_blocks) {
  out <- cbind(1L, n_blocks)
  width <- n_blocks %/% 2L
  while (width >= 1L) {
    from <- seq(1L, n_blocks - width + 1L, by = max(1L, width %/% 2L))
    out <- rbind(out, cbind(from, from + width - 1L, deparse.level = 0))
    width <- width %/% 2L
  }
  unique(out)
}

# Interval end points from the data: for each of n_grid probabilities, the
# distinct outcome whose cumulative count is nearest, or both if two are
# equally near. The resulting set of intervals for -y mirrors that for y, so
# the test does not depend on the sign of the outcome.
symmetric_cuts <- function(y, n_grid) {
  values <- sort(unique(y))
  count <- cumsum(tabulate(match(y, values)))
  values <- values[-length(values)]
  count <- count[-length(count)]
  if (length(values) <= n_grid) return(values)
  near <- lapply(seq(0.02, 0.98, length.out = n_grid) * length(y), function(m) {
    gap <- abs(count - m)
    which(gap <= min(gap) + 1e-9)
  })
  values[sort(unique(unlist(near)))]
}
