# iv_mw() with a covariate: series-regression estimates of the conditional
# joint distribution of (Y, D) in each instrument cell, robust standard
# errors, and critical values from redrawing the instrument. Not exported.

# Mourifie-Wan inequalities given one covariate x. For every pair of
# instrument cells (lo, hi), every x and every interval A of the outcome,
#   P(Y in A, D = 1 | x, lo) <= P(Y in A, D = 1 | x, hi) and
#   P(Y in A, D = 0 | x, hi) <= P(Y in A, D = 0 | x, lo).
# All intervals are needed. Lower half-lines alone miss violations in the
# upper tail and make the answer depend on the sign of the outcome.
#
# Statistic. In each cell the indicator 1{Y in A, D = d} is regressed on a
# polynomial b(x). The statistic is the largest violation divided by its
# heteroscedasticity-robust standard error, over a grid of x and of intervals,
# and for the average over x.
# The standard error is at least `se_floor` * sqrt(h_lo(x) + h_hi(x)), with
# h(x) = b(x)' (B'B)^-1 b(x). An indicator with standard deviation s has
# standard error s * sqrt(h(x)), so this floors s, as xi does in Kitagawa
# (2015) equation 2.1. With b(x) = 1 the statistic is Kitagawa's.
#
# Critical values: the instrument is redrawn, and the whole statistic with its
# standard errors is recomputed. This is not in the paper. The argument:
#
# (a) The null is a set of inequalities. Its boundary is (Y, D) independent of
#     Z given x: all of them bind. There, given (Y, D, x) for every row, each
#     Z_i is a separate draw with P(Z_i = hi) = e(x_i), whatever (Y_i, D_i)
#     is. So with e known, redrawing Z from e(x) and holding the rest fixed
#     gives the exact distribution of any statistic, in any sample size. Here
#     e is estimated by a logit on the same polynomial. The draws satisfy the
#     null whatever the estimate is; an error in e only shifts how the rows
#     are split between the cells at each x.
# (b) Away from the boundary, some inequalities are slack. The draws have the
#     pooled law H(. | x) = (1 - e(x)) P_lo + e(x) P_hi in both cells. For
#     inequalities that bind at x, P_lo = P_hi = H on the event, and the
#     covariances agree as in note (b) of kitagawa_core.R, read given x. So
#     the draws reproduce the binding part of the supremum, and add the rest.
# (c) A polynomial that fits badly gives the two cells different errors when
#     the cells have different distributions of x. The draws keep those
#     distributions, so they carry the same errors.
# (d) If each inequality holds at every x, it holds for the average over any
#     distribution of x. The average over the sample is tested as well, as one
#     more row of the grid: the mean of the basis, which is (1, 0, ..., 0)
#     since the polynomials are orthogonal to the constant. If x is
#     irrelevant this is close to Kitagawa's statistic, so conditioning on
#     noise costs little power. Notes (a) to (c) cover it like any other row.
# (e) More than two instrument values, and the direction of the first stage:
#     as in notes (a) and (d) of kitagawa_core.R, pair by pair.
#
# `adaptive` drops from the draws the inequalities whose observed value is
# below -kappa_n, following Andrews and Soares (2010).

#' @noRd
mw_clr_test <- function(y, d_num, z_num, x, n_boot, parallel,
                        orders = 3L, selected = orders,
                        x_grid_size = 20L,
                        y_grid_size = 50L,
                        adaptive = TRUE,
                        se_floor = 0.15,
                        z_labels = NULL) {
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

  cuts <- symmetric_cuts(y, y_grid_size)
  x_grid <- sort(unique(stats::quantile(
    x, probs = seq(0.1, 0.9, length.out = x_grid_size), names = FALSE
  )))
  events <- mw_events(findInterval(y, cuts, left.open = TRUE) + 1L,
                      length(cuts) + 1L, d_num, length(x_grid) + 1L)
  bases <- lapply(orders, function(p) {
    b <- stats::poly(x, p)
    list(rows = cbind(1, b * sqrt(n)),
         grid = rbind(cbind(1, stats::predict(b, x_grid) * sqrt(n)),
                      c(1, rep(0, p))))  # the average over x, note (d)
  })
  main <- match(selected, orders)
  kappa_n <- if (adaptive) sqrt(log(log(max(n, 3)))) else Inf

  pairs <- which(upper.tri(diag(n_cells)), arr.ind = TRUE)
  runs <- lapply(seq_len(nrow(pairs)), function(j) {
    lo <- pairs[[j, 1L]]
    hi <- pairs[[j, 2L]]
    in_pair <- cell == lo | cell == hi
    is_hi <- (cell == hi)[in_pair]
    rows <- which(in_pair)
    xi_of <- function(b, is_hi) {
      mw_studentised(b, events, rows[!is_hi], rows[is_hi], se_floor)
    }
    observed <- lapply(bases, xi_of, is_hi = is_hi)
    if (any(vapply(observed, is.null, logical(1)))) {
      cli::cli_abort(c(
        "Series basis is rank-deficient in a Z cell (n = {min(sum(is_hi), sum(!is_hi))}, basis_order = {max(orders)}).",
        i = "Reduce {.arg basis_order} or ensure {.arg x} has adequate within-cell variation."
      ))
    }
    e <- mw_propensity(is_hi, bases[[length(bases)]]$rows[rows, , drop = FALSE])
    # Forward: `lo` has the smaller first stage. Backward: `hi` has.
    keep <- lapply(observed, function(xi) {
      list(forward = which(xi >= -kappa_n), backward = which(-xi >= -kappa_n))
    })
    one_draw <- function() {
      for (try in 1:200) {
        redrawn <- stats::runif(length(rows)) < e
        xi <- lapply(bases, xi_of, is_hi = redrawn)
        if (!any(vapply(xi, is.null, logical(1)))) {
          return(c(
            max(0, unlist(Map(function(v, k) v[k$forward], xi, keep))),
            max(0, unlist(Map(function(v, k) -v[k$backward], xi, keep)))
          ))
        }
      }
      cli::cli_abort(c(
        "Could not redraw the instrument: a Z cell is too small for {.arg basis_order} = {max(orders)}.",
        i = "Reduce {.arg basis_order}."
      ))
    }
    boot <- par_lapply(seq_len(n_boot), function(b) one_draw(),
                       parallel && n_boot >= 100L)
    boot <- matrix(as.numeric(unlist(boot)), ncol = 2L, byrow = TRUE)
    xi <- observed[[main]]
    obs <- cbind(max(0, xi), max(0, -xi))
    p <- boot_p(boot, obs)
    reversed <- isTRUE(p[2L] > p[1L])
    list(lo = lo, hi = hi, xi = if (reversed) -xi else xi, reversed = reversed,
         statistic = obs[[1L + reversed]], boot = boot[, 1L + reversed], e = e)
  })

  boot_stats <- do.call(pmax, lapply(runs, `[[`, "boot"))
  by_pair <- vapply(runs, `[[`, numeric(1), "statistic")
  statistic <- max(by_pair)
  binding <- NULL
  if (statistic > 0) {
    r <- runs[[which.max(by_pair)]]
    pos <- arrayInd(which.max(r$xi), dim(r$xi))
    end <- events$ends[pos[1L], ]
    edge <- c(-Inf, cuts, Inf)
    binding <- list(
      z_low = z_label(if (r$reversed) r$hi else r$lo),
      z_high = z_label(if (r$reversed) r$lo else r$hi),
      d = pos[3L] - 1L,
      x = c(x_grid, NA_real_)[pos[2L]],
      y = edge[end[[2L]]],
      y_lower = edge[end[[1L]]],
      y_upper = edge[end[[2L]]]
    )
  }
  list(
    statistic = statistic,
    p_value = boot_p(matrix(boot_stats), matrix(statistic)),
    boot_stats = boot_stats,
    binding = binding,
    reversed = any(vapply(runs, `[[`, logical(1), "reversed")),
    n = n,
    kappa_n = kappa_n,
    basis_order = selected
  )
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

# P(Z = hi | x) for the rows of one pair, by a logit on the basis. Newton steps
# are halved until the likelihood rises: glm.fit() can diverge to fitted
# values of 1 for every row when one cell is small and x predicts it well. The
# ridge term (columns have variance 1) changes fitted values by less than 0.01
# in the designs of data-raw/size-study, and keeps the fit finite if x
# separates the cells.
mw_propensity <- function(is_hi, basis, ridge = 1e-3) {
  penalty <- ridge * c(0, rep(1, ncol(basis) - 1L))
  loss <- function(beta) {
    eta <- drop(basis %*% beta)
    sum(penalty * beta^2) / 2 - sum(stats::plogis(ifelse(is_hi, eta, -eta), log.p = TRUE))
  }
  beta <- c(stats::qlogis(mean(is_hi)), rep(0, ncol(basis) - 1L))
  now <- loss(beta)
  for (step in 1:100) {
    e <- stats::plogis(drop(basis %*% beta))
    score <- crossprod(basis, is_hi - e) - penalty * beta
    move <- drop(solve(crossprod(basis * (e * (1 - e)), basis) + diag(penalty + 1e-10),
                       score))
    size <- 1
    while (size > 1e-6 && !isTRUE(loss(beta + size * move) <= now)) size <- size / 2
    if (size <= 1e-6) break
    beta <- beta + size * move
    gain <- now - loss(beta)
    now <- now - gain
    if (gain < 1e-10) break
  }
  stats::plogis(drop(basis %*% beta))
}

# Studentised differences between two cells, as an array of intervals x grid
# of x x treatment (0, 1). Positive values violate the inequality when the
# first cell has the lower first stage. NULL if a cell is rank-deficient.
mw_studentised <- function(basis, events, rows_lo, rows_hi, se_floor) {
  lo <- mw_cell(basis, events, rows_lo)
  hi <- mw_cell(basis, events, rows_hi)
  if (is.null(lo) || is.null(hi)) return(NULL)
  n_events <- nrow(events$ends)
  floor_x <- rep(se_floor * sqrt(lo$h + hi$h), each = n_events)
  out <- vapply(1:2, function(d) {
    gap <- if (d == 2L) lo$p[[d]] - hi$p[[d]] else hi$p[[d]] - lo$p[[d]]
    gap / pmax.int(sqrt(pmax.int(lo$v[[d]] + hi$v[[d]], 0)), floor_x)
  }, numeric(length(floor_x)))
  array(out, c(n_events, nrow(basis$grid), 2L))
}

# For one cell: fitted share p and its robust variance v for every interval
# and every grid value of x, as vectors with intervals running fastest. The
# fit at x is sum_i omega_i 1_A(i) with omega_i = b(x)' (B'B)^-1 b_i, and the
# variance is sum_i omega_i^2 (1_A(i) - b_i' beta_A)^2, that is
#   Q_A - 2 beta_A' X_A + beta_A' O beta_A,
# Q_A = sum_A omega_i^2, X_A = sum_A omega_i^2 b_i, O = sum_i omega_i^2 b_i b_i'.
# All of these add up over outcome bins. For A = (a, b] each is the difference
# of two cumulative sums, so the variance splits into a term in a, a term in b
# and twice the products of the two, H below.
mw_cell <- function(basis, events, rows) {
  b <- basis$rows[rows, , drop = FALSE]
  k <- ncol(b)
  if (length(rows) <= k) return(NULL)
  gram <- crossprod(b)
  if (rcond(gram) < 1e-10) return(NULL)
  inverse <- chol2inv(chol(gram))
  load <- basis$grid %*% inverse
  omega <- tcrossprod(b, load)
  omega2 <- omega^2
  n_x <- ncol(omega)
  n_bins <- events$n_bins
  nodes <- n_bins + 1L
  category <- events$bin[rows] + n_bins * events$d[rows]
  sums <- matrix(0, 2L * n_bins, 2L * n_x + k + k * n_x)
  s <- rowsum(cbind(omega, omega2, b,
                    do.call(cbind, lapply(seq_len(k), function(j) omega2 * b[, j]))),
              category)
  sums[as.integer(rownames(s)), ] <- s
  jj <- rep(seq_len(k), k)
  kk <- rep(seq_len(k), each = k)
  outer_x <- crossprod(b[, jj, drop = FALSE] * b[, kk, drop = FALSE], omega2)
  p <- v <- vector("list", 2L)
  for (d in 1:2) {
    cum <- rbind(0, sums[(d - 1L) * n_bins + seq_len(n_bins), , drop = FALSE])
    for (g in seq_len(n_bins)) cum[g + 1L, ] <- cum[g + 1L, ] + cum[g, ]
    share <- cum[, seq_len(n_x), drop = FALSE]
    q <- cum[, n_x + seq_len(n_x), drop = FALSE]
    beta <- cum[, 2L * n_x + seq_len(k), drop = FALSE] %*% inverse
    # One row per node and value of x, one column per basis term.
    x_sum <- matrix(cum[, 2L * n_x + k + seq_len(k * n_x)], ncol = k)
    o_beta <- matrix(0, nodes * n_x, k)
    for (j in seq_len(k)) {
      o_beta[, j] <- beta %*% outer_x[(j - 1L) * k + seq_len(k), , drop = FALSE]
    }
    beta_x <- beta[rep(seq_len(nodes), n_x), , drop = FALSE]
    linear <- 2 * rowSums(beta_x * x_sum)
    square <- rowSums(beta_x * o_beta)
    cross <- tcrossprod(beta, x_sum - o_beta / 2)
    v[[d]] <- (as.vector(q) - linear + square)[events$upper] +
      (square - as.vector(q) - linear)[events$lower] +
      2 * (cross[events$pair] + cross[events$pair_flipped])
    p[[d]] <- share[events$upper] - share[events$lower]
  }
  list(p = p, v = v, h = rowSums(load * basis$grid))
}

# Positions of each interval's ends in the node tables of mw_cell().
mw_events <- function(bin, n_bins, d, n_x) {
  ends <- which(upper.tri(diag(n_bins + 1L)), arr.ind = TRUE)
  nodes <- n_bins + 1L
  shift <- rep((seq_len(n_x) - 1L) * nodes, each = nrow(ends))
  lower <- ends[, 1L] + shift
  upper <- ends[, 2L] + shift
  list(bin = bin, n_bins = n_bins, d = d, ends = ends,
       lower = lower, upper = upper,
       pair = ends[, 2L] + (lower - 1L) * nodes,
       pair_flipped = ends[, 1L] + (upper - 1L) * nodes)
}

# K-fold cross-validated selection of the polynomial basis order for
# the series-regression conditional CDF estimator. Loss is squared
# prediction error of the indicator 1{Y <= y, D = d} on the
# polynomial(X) basis, averaged across a coarse y-grid, both d levels,
# and every Z cell. Candidates default to 2:5 (quadratic to quintic).
#
# Runtime scales with n_folds x length(candidates); at n_folds = 5 and
# four candidates this is 20 times a single-order fit. Fast for
# typical (n < 10000) designs.
#
# Not exported.
#' @noRd
mw_select_basis_order <- function(y, d_num, z_num, x,
                                  candidates = 2:5,
                                  n_folds = 5L,
                                  y_grid_size = 10L) {
  n <- length(y)
  x_str <- as.numeric(scale(x))
  d_vals <- sort(unique(d_num))
  z_levels <- sort(unique(z_num))
  K <- length(z_levels)

  # Coarse y-grid for CV; the final test uses the finer y_grid_size.
  y_probs <- seq(0.1, 0.9, length.out = y_grid_size)
  y_grid <- sort(unique(stats::quantile(y, probs = y_probs, names = FALSE)))
  G <- length(y_grid)
  leY <- outer(y, y_grid, "<=")

  make_basis <- function(v, order) {
    out <- matrix(1, nrow = length(v), ncol = order + 1L)
    for (p in seq_len(order)) out[, p + 1L] <- v^p
    out
  }

  # CV fold assignment, stratified within each Z cell so every fold
  # contains observations from every instrument level.
  fold_id <- integer(n)
  for (k in seq_len(K)) {
    idx <- which(z_num == z_levels[k])
    if (length(idx) == 0L) next
    fold_id[idx] <- sample(rep_len(seq_len(n_folds), length(idx)))
  }

  mse_by_order <- numeric(length(candidates))
  for (p_idx in seq_along(candidates)) {
    p <- candidates[p_idx]
    total_sq_err <- 0
    n_terms <- 0L
    for (fold in seq_len(n_folds)) {
      train <- which(fold_id != fold)
      test  <- which(fold_id == fold)
      if (length(train) == 0L || length(test) == 0L) next
      for (k in seq_len(K)) {
        idx_tr <- train[z_num[train] == z_levels[k]]
        idx_te <- test[z_num[test] == z_levels[k]]
        if (length(idx_tr) <= p + 1L || length(idx_te) == 0L) next
        B_tr <- make_basis(x_str[idx_tr], p)
        B_te <- make_basis(x_str[idx_te], p)
        BtB_inv <- tryCatch(
          solve(crossprod(B_tr) + diag(1e-8, p + 1L)),
          error = function(e) NULL
        )
        if (is.null(BtB_inv)) next
        for (dv in d_vals) {
          ind_mask_tr <- d_num[idx_tr] == dv
          ind_mask_te <- d_num[idx_te] == dv
          ind_tr <- leY[idx_tr, , drop = FALSE] * ind_mask_tr
          ind_te <- leY[idx_te, , drop = FALSE] * ind_mask_te
          beta <- BtB_inv %*% (t(B_tr) %*% ind_tr)
          pred_te <- B_te %*% beta
          total_sq_err <- total_sq_err + sum((ind_te - pred_te)^2)
          n_terms <- n_terms + length(ind_te)
        }
      }
    }
    mse_by_order[p_idx] <- if (n_terms > 0L) total_sq_err / n_terms else Inf
  }
  list(
    selected = candidates[which.min(mse_by_order)],
    mse = stats::setNames(mse_by_order, candidates),
    candidates = candidates
  )
}
