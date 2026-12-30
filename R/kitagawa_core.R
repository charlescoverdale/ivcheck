# Computational core for the one-sided Kolmogorov-Smirnov tests of the
# Imbens-Angrist (1994) IV-validity inequalities. Used by iv_kitagawa() and
# by iv_mw() without covariates. Not exported.
#
# Statistic. Kitagawa (2015) equation 2.1 for a pair of instrument cells;
# the largest value over pairs when there are more than two cells. Equation
# 3.2 takes neighbouring pairs only. All pairs are used here: the
# inequalities chain, so they hold for every pair if they hold for
# neighbours.
#
# Bootstrap. Kitagawa (2015) Algorithm 2.1, step 1, draws both cells "randomly
# with replacement" from the pooled sample; step 2 recomputes the statistic,
# including its standard error, in each draw. Algorithm 3.1 does the same for
# each pair of cells, from that pair's own pool.
#
# Where this goes beyond the paper:
#
# (a) Pairs that share a cell. As in Algorithm 3.1 the pairs are redrawn
#     separately, so their dependence is not reproduced. The size is still
#     controlled. Let p_k = P*(T*_k > c) at the critical value c. Independent
#     draws give prod(1 - p_k) = 1 - alpha, so, whatever the true dependence,
#     P(max T_k > c) <= sum(p_k) <= -sum(log(1 - p_k)) = -log(1 - alpha),
#     which is 0.0513 at alpha = 0.05.
#
# (b) Multivalued treatment. The rows (Y, D) are redrawn whole. Take a pair of
#     cells with laws P and Q and pool H = a P + (1 - a) Q. For ordered D the
#     tested events are {Y in A, D = d_max}, {Y in A, D = d_min} and {D <= c}
#     (Sun 2023, equation 10); for unordered D they are {Y in A, D = d}. Only
#     events with P(e) = Q(e) = H(e) matter in the limit. For two such events
#     the probability of both occurring is zero (different treatment levels),
#     that of one of them (D = d_min inside D <= c), or that of a smaller
#     event that also binds (if P <= Q on every subset of e and P(e) = Q(e),
#     then P = Q on every subset of e). So H reproduces their covariances, and
#     the pooled supremum, which runs over all events, is at least as large.
#     This is the argument of Kitagawa's Theorem 2.1 with more events.
#
# (c) Survey weights. Each cell share is a weighted mean, with variance
#     sum(w^2 (1_A - P)^2) / sum(w)^2; without weights that is P (1 - P) / m.
#     Weights are scaled to mean one in each cell. In each draw, rows (Y, D)
#     come from the pool with probability proportional to their weight, and
#     each takes a weight drawn at random from its own cell. Every share then
#     has the pooled weighted share as its mean in both cells, which is the
#     boundary of the null, and each cell keeps how uneven its weights are.
#     That matters in finite samples: a few large weights in one cell give its
#     shares heavier tails than their standard errors suggest. Redrawing rows
#     together with their weights mixes the two cells' weights, and rejected
#     15% of the time at the 5% level with even weights in one cell and
#     lognormal weights in the other. The draws ignore any relation between
#     the weight and (Y, D). Each share is divided by its own standard error,
#     so that relation enters only through the correlation between events;
#     data-raw/size-study has designs with weights that depend on the outcome.
#     That holds in large samples only. With a design effect of 2.7 in one cell of
#     60 to 300 rows the 5% test rejects 11 to 14% of the time (see the help).
#     With equal weights within cells this is Algorithm 2.1.
#
# (d) Direction of the first stage. Kitagawa takes it as known. Here it is
#     estimated, and with a weak first stage it is sometimes estimated the
#     wrong way round; the compliers then look like a violation. The null
#     "valid in one direction or the other" is a union, and a union is
#     rejected at level alpha only if each part is (the intersection-union
#     principle; Berger 1982, Technometrics 24, 295-300). So each pair
#     is tested both ways and the direction with the larger p-value is kept,
#     the estimated one on a tie. With a clear first stage the wrong direction
#     has a p-value of zero and nothing changes.

#' @noRd
kitagawa_core_test <- function(y, d_num, z_num, n_boot, parallel,
                               weighting = c("variance", "unweighted"),
                               weights = NULL,
                               se_floor = 0.15,
                               y_grid_size = 50L,
                               d_labels = NULL,
                               z_labels = NULL,
                               treatment_order = c("ordered", "unordered"),
                               monotonicity_set = NULL,
                               multiplier = NULL) {
  weighting <- match.arg(weighting)
  treatment_order <- match.arg(treatment_order)
  studentise <- weighting == "variance"

  w <- check_weights(weights, length(y))
  keep <- w > 0
  if (!all(keep)) {
    y <- y[keep]
    d_num <- d_num[keep]
    z_num <- z_num[keep]
    w <- w[keep]
    if (length(unique(z_num)) < 2L || length(unique(d_num)) < 2L) {
      cli::cli_abort("{.arg d} and {.arg z} must each vary among rows with positive weight.")
    }
  }
  n <- length(y)

  d_vals <- sort(unique(d_num))
  n_levels <- length(d_vals)
  multivalued <- n_levels > 2L
  unordered <- multivalued && treatment_order == "unordered"
  if (unordered && is.null(monotonicity_set)) {
    cli::cli_abort(c(
      "{.arg monotonicity_set} is required when {.arg treatment_order} is {.val unordered}.",
      i = "Supply a {.cls data.frame} with columns {.val d}, {.val z_from}, {.val z_to} listing the triples for which {.code 1{{D_{{z_to}} = d}} <= 1{{D_{{z_from}} = d}}} holds almost surely (Sun 2023 Assumption 2.4(iii))."
    ))
  }
  if (!unordered && !is.null(monotonicity_set)) {
    cli::cli_warn(
      "{.arg monotonicity_set} is ignored when {.arg treatment_order} is {.val ordered} or the treatment is binary."
    )
  }

  # Instrument cells in order of the estimated first stage E[D | Z].
  z_levels <- sort(unique(z_num))
  first_stage <- vapply(z_levels, function(k) {
    stats::weighted.mean(d_num[z_num == k], w[z_num == k])
  }, numeric(1))
  z_levels <- z_levels[order(first_stage)]
  n_cells <- length(z_levels)
  cell <- match(z_num, z_levels)
  z_label <- function(k) if (is.null(z_labels)) z_levels[k] else z_labels[z_levels[k]]
  d_label <- function(l) if (is.null(d_labels)) d_vals[l] else d_labels[d_vals[l] + 1L]

  # Effective cell size: the row count without weights, Kish's with them.
  n_eff <- vapply(seq_len(n_cells), function(k) {
    sum(w[cell == k])^2 / sum(w[cell == k]^2)
  }, numeric(1))
  warn_small_cells(tabulate(cell, n_cells), n_eff)

  # Outcome grid. The paper's supremum runs over intervals between sample
  # points. With more distinct outcomes than y_grid_size, a quantile grid is
  # used instead, which can only lower the statistic. The grid depends on the
  # pooled outcomes alone, and the pooled bootstrap holds those fixed.
  y_grid <- sort(unique(y))
  if (length(y_grid) > y_grid_size) {
    y_grid <- sort(unique(stats::quantile(
      y, probs = seq(0, 1, length.out = y_grid_size), names = FALSE
    )))
  }
  n_bins <- length(y_grid)
  bin <- findInterval(y, y_grid, left.open = TRUE) + 1L
  level <- match(d_num, d_vals)
  category <- bin + n_bins * (level - 1L)
  n_cat <- n_bins * n_levels

  # Comparisons: one per pair of cells, each with its outcome inequalities
  # (level, sign). Sign +1 means the share must not be larger in the first
  # cell; -1 means it must not be larger in the second.
  if (unordered) {
    from <- match(monotonicity_set$z_from, z_levels)
    to <- match(monotonicity_set$z_to, z_levels)
    lev <- match(monotonicity_set$d, d_vals)
    if (anyNA(lev)) {
      cli::cli_abort("{.arg monotonicity_set$d} contains values not in the observed treatment levels.")
    }
    if (anyNA(from) || anyNA(to)) {
      cli::cli_abort("{.arg monotonicity_set$z_from} / {.arg z_to} contain values not in the observed instrument levels.")
    }
    pair_id <- paste(pmin(from, to), pmax(from, to))
    comparisons <- lapply(unique(pair_id), function(id) {
      r <- which(pair_id == id)
      lo <- min(from[r[1L]], to[r[1L]])
      list(lo = lo, hi = max(from[r[1L]], to[r[1L]]), levels = lev[r],
           signs = ifelse(from[r] == lo, -1, 1), dominance = FALSE)
    })
  } else {
    pairs <- which(upper.tri(diag(n_cells)), arr.ind = TRUE)
    comparisons <- lapply(seq_len(nrow(pairs)), function(j) {
      lo <- pairs[[j, 1L]]
      hi <- pairs[[j, 2L]]
      list(lo = lo, hi = hi, levels = c(n_levels, 1L), signs = c(1, -1),
           dominance = multivalued && hi == lo + 1L)
    })
  }

  # Observed shares per cell, then draws for each comparison.
  cell_counts <- lapply(seq_len(n_cells), function(k) {
    i <- cell == k
    list(w1 = sum_by(w[i], category[i], n_cat),
         w2 = sum_by(w[i]^2, category[i], n_cat))
  })
  shares <- lapply(cell_counts, count_shares, n_bins = n_bins)
  run_one <- function(cmp) {
    obs <- compare_cells(shares[[cmp$lo]], shares[[cmp$hi]], cmp, se_floor,
                         studentise)
    boot <- if (n_boot < 1L) {
      matrix(numeric(0), 0L, 2L)
    } else if (is.null(multiplier)) {
      pooled_draws(cmp, cell, category, w, n_boot, n_bins, n_cat, se_floor,
                   studentise)
    }
    list(obs = obs, boot = boot)
  }
  runs <- if (length(comparisons) >= 10L && is.null(multiplier)) {
    par_lapply(comparisons, run_one, parallel && n_boot >= 100L)
  } else {
    lapply(comparisons, run_one)
  }
  observed <- t(vapply(runs, function(r) r$obs[1L, ], numeric(2)))

  reversed <- rep(FALSE, length(runs))
  if (is.null(multiplier)) {
    if (!unordered) {
      p_pair <- t(vapply(runs, function(r) boot_p(r$boot, r$obs), numeric(2)))
      reversed <- p_pair[, 2L] > p_pair[, 1L]
      reversed[is.na(reversed)] <- FALSE
    }
    boot_stats <- do.call(pmax, Map(function(r, rev) r$boot[, 1L + rev],
                                    runs, reversed))
  } else {
    boot_stats <- multiplier_draws(comparisons, cell, category, w, shares,
                                   n_boot, n_bins, n_cat, se_floor,
                                   studentise, multiplier, parallel)
  }
  by_pair <- ifelse(reversed, observed[, 2L], observed[, 1L])
  statistic <- max(by_pair)

  binding <- NULL
  if (statistic > 0) {
    j <- which.max(by_pair)
    binding <- describe_binding(comparisons[[j]], reversed[j], shares, se_floor,
                                studentise, y_grid, z_label, d_label, unordered)
  }

  list(
    statistic = statistic,
    p_value = boot_p(matrix(boot_stats), matrix(statistic)),
    boot_stats = boot_stats,
    binding = binding,
    reversed = any(reversed),
    n = n,
    weighting = weighting,
    n_treatment_levels = n_levels,
    multivalued = multivalued
  )
}

# Share of draws at or above each observed value. The tolerance keeps exact
# ties, which are common with discrete outcomes, on the right side.
boot_p <- function(boot, obs) {
  if (nrow(boot) == 0L) return(rep(NA_real_, ncol(boot)))
  vapply(seq_len(ncol(boot)), function(j) {
    mean(boot[, j] >= obs[1L, j] * (1 - 1e-10))
  }, numeric(1))
}

# Sums of x by category 1..n_cat, with zeros for empty categories.
sum_by <- function(x, category, n_cat) {
  out <- numeric(n_cat)
  s <- rowsum(x, category)
  out[as.integer(rownames(s))] <- s[, 1L]
  matrix(out)
}

# From weighted counts by category (rows) and draw (columns) to cumulative
# shares. p[[l]] and q[[l]] are draws x (n_bins + 1) matrices for treatment
# level l: p holds sum(w 1_A) / sum(w), q holds sum(w^2 1_A) / sum(w)^2.
count_shares <- function(counts, n_bins) {
  n_levels <- nrow(counts$w1) %/% n_bins
  total <- colSums(counts$w1)
  cumulate <- function(x, denominator) {
    lapply(seq_len(n_levels), function(l) {
      m <- x[(l - 1L) * n_bins + seq_len(n_bins), , drop = FALSE]
      m <- rbind(0, m)
      for (g in seq_len(n_bins)) m[g + 1L, ] <- m[g + 1L, ] + m[g, ]
      t(m) / denominator
    })
  }
  list(p = cumulate(counts$w1, total), q = cumulate(counts$w2, total^2),
       q_total = colSums(counts$w2) / total^2)
}

# Variance of a weighted share: sum(w^2 (1_A - P)^2) / sum(w)^2.
share_var <- function(p, q, q_total) q * (1 - 2 * p) + p^2 * q_total

# Largest standardised violation for one pair of cells, one row per draw.
# Column 1: the first cell has the lower first stage. Column 2: the reverse.
compare_cells <- function(a, b, cmp, se_floor, studentise) {
  base <- sqrt(a$q_total + b$q_total)
  forward <- backward <- numeric(length(base))
  update <- function(pa, qa, pb, qb, sign) {
    se <- if (studentise) {
      v <- share_var(pa, qa, a$q_total) + share_var(pb, qb, b$q_total)
      pmax.int(sqrt(pmax.int(v, 0)), se_floor * base)
    } else {
      base
    }
    t <- sign * (pa - pb) / se
    forward <<- pmax.int(forward, t)
    backward <<- pmax.int(backward, -t)
  }
  for (j in seq_along(cmp$levels)) {
    l <- cmp$levels[j]
    pa <- a$p[[l]]
    pb <- b$p[[l]]
    qa <- a$q[[l]]
    qb <- b$q[[l]]
    n_nodes <- ncol(pa)
    for (lower in seq_len(n_nodes - 1L)) {
      for (upper in (lower + 1L):n_nodes) {
        update(pa[, upper] - pa[, lower], qa[, upper] - qa[, lower],
               pb[, upper] - pb[, lower], qb[, upper] - qb[, lower],
               cmp$signs[j])
      }
    }
  }
  if (cmp$dominance) {
    # Sun (2023) equation 10, second line: P(D <= c | Z) must not rise.
    last <- ncol(a$p[[1L]])
    pa <- qa <- pb <- qb <- 0
    for (l in seq_len(length(a$p) - 1L)) {
      pa <- pa + a$p[[l]][, last]
      qa <- qa + a$q[[l]][, last]
      pb <- pb + b$p[[l]][, last]
      qb <- qb + b$q[[l]][, last]
      update(pa, qa, pb, qb, -1)
    }
  }
  cbind(forward, backward)
}

# Kitagawa (2015) Algorithms 2.1 and 3.1 for one pair of cells. Without
# weights the statistic depends on a draw only through the counts by category,
# which are multinomial, so they are drawn directly. With weights, see note (c).
pooled_draws <- function(cmp, cell, category, w, n_boot, n_bins, n_cat,
                         se_floor, studentise) {
  in_lo <- cell == cmp$lo
  in_hi <- cell == cmp$hi
  w_lo <- w[in_lo] / mean(w[in_lo])
  w_hi <- w[in_hi] / mean(w[in_hi])
  cats <- c(category[in_lo], category[in_hi])
  w_pool <- c(w_lo, w_hi)
  even <- max(abs(w_pool - 1)) < 1e-10
  size <- tabulate(cats, n_cat)

  draw_shares <- function(w_cell, b) {
    m <- length(w_cell)
    if (even) {
      counts <- stats::rmultinom(b, m, size)
      return(count_shares(list(w1 = counts, w2 = counts), n_bins))
    }
    rows <- sample.int(length(cats), m * b, replace = TRUE, prob = w_pool)
    v <- w_cell[sample.int(m, m * b, replace = TRUE)]
    s <- rowsum(cbind(v, v^2), cats[rows] + n_cat * rep(seq_len(b) - 1L, each = m))
    sums <- matrix(0, n_cat * b, 2L)
    sums[as.integer(rownames(s)), ] <- s
    count_shares(list(w1 = matrix(sums[, 1L], n_cat), w2 = matrix(sums[, 2L], n_cat)),
                 n_bins)
  }
  # In blocks, to keep the memory small for long bootstraps and large samples.
  per_block <- if (even) 500 else max(1, min(500, floor(1e6 / length(cats))))
  blocks <- split(seq_len(n_boot), (seq_len(n_boot) - 1L) %/% per_block)
  do.call(rbind, lapply(blocks, function(i) {
    a <- draw_shares(w_lo, length(i))
    b <- draw_shares(w_hi, length(i))
    compare_cells(a, b, cmp, se_floor, studentise)
  }))
}

# The bootstrap of versions up to 0.1.3, kept for the `multiplier` argument.
# Each cell's deviations from its own mean are multiplied by random signs and
# divided by the observed standard error, in the estimated direction.
multiplier_draws <- function(comparisons, cell, category, w, shares, n_boot,
                             n_bins, n_cat, se_floor, studentise, multiplier,
                             parallel) {
  n <- length(w)
  n_cells <- length(shares)
  total <- vapply(seq_len(n_cells), function(k) sum(w[cell == k]), numeric(1))
  draw <- switch(multiplier,
    rademacher = function() sample(c(-1, 1), n, replace = TRUE),
    gaussian = function() stats::rnorm(n),
    mammen = function() {
      # Mammen (1993) two-point distribution: mean 0, variance 1, skewness 1.
      phi <- (1 + sqrt(5)) / 2
      ifelse(stats::runif(n) < (sqrt(5) + 1) / (2 * sqrt(5)), -(phi - 1), phi)
    }
  )
  # Standard errors and (level, sign) terms do not change between draws.
  terms <- unlist(lapply(comparisons, function(cmp) {
    a <- shares[[cmp$lo]]
    b <- shares[[cmp$hi]]
    base <- sqrt(a$q_total + b$q_total)
    se_of <- function(pa, qa, pb, qb) {
      if (!studentise) return(array(base, dim(as.matrix(pa))))
      v <- share_var(pa, qa, a$q_total) + share_var(pb, qb, b$q_total)
      pmax(sqrt(pmax(v, 0)), se_floor * base)
    }
    spread <- function(x) t(outer(x[1L, ], x[1L, ], "-"))
    out <- lapply(seq_along(cmp$levels), function(j) {
      l <- cmp$levels[j]
      se <- se_of(spread(a$p[[l]]), spread(a$q[[l]]), spread(b$p[[l]]),
                  spread(b$q[[l]]))
      list(lo = cmp$lo, hi = cmp$hi, level = l, sign = cmp$signs[j], se = se)
    })
    if (cmp$dominance) {
      last <- n_bins + 1L
      cum <- function(x) cumsum(vapply(x, function(m) m[1L, last], numeric(1)))
      out <- c(out, list(list(
        lo = cmp$lo, hi = cmp$hi, level = NA, sign = -1,
        se = se_of(cum(a$p), cum(a$q), cum(b$p), cum(b$q))
      )))
    }
    out
  }), recursive = FALSE)

  one_boot <- function() {
    v <- draw() * w
    dev <- lapply(seq_len(n_cells), function(k) {
      i <- cell == k
      s <- matrix(sum_by(v[i], category[i], n_cat), n_bins)
      own <- vapply(shares[[k]]$p, function(m) m[1L, ], numeric(n_bins + 1L))
      cum <- rbind(0, apply(s, 2L, cumsum))
      (cum - sum(v[i]) * own) / total[k]
    })
    best <- 0
    for (term in terms) {
      gap <- if (is.na(term$level)) {
        last <- n_bins + 1L
        cumsum(dev[[term$lo]][last, ]) - cumsum(dev[[term$hi]][last, ])
      } else {
        x <- dev[[term$lo]][, term$level] - dev[[term$hi]][, term$level]
        g <- t(outer(x, x, "-"))
        g[lower.tri(g)] <- 0
        g
      }
      best <- max(best, term$sign * gap / term$se)
    }
    best
  }
  par_boot(n_boot, one_boot, parallel)
}

# Where the largest violation lies, for the selected pair and direction.
describe_binding <- function(cmp, reversed, shares, se_floor, studentise,
                             y_grid, z_label, d_label, unordered) {
  a <- shares[[cmp$lo]]
  b <- shares[[cmp$hi]]
  base <- sqrt(a$q_total + b$q_total)
  gap <- function(pa, qa, pb, qb, sign) {
    if (reversed) sign <- -sign
    se <- if (studentise) {
      v <- share_var(pa, qa, a$q_total) + share_var(pb, qb, b$q_total)
      pmax(sqrt(pmax(v, 0)), se_floor * base)
    } else {
      base
    }
    sign * (pa - pb) / se
  }
  spread <- function(x) t(outer(x[1L, ], x[1L, ], "-"))
  ends <- if (reversed) c(cmp$hi, cmp$lo) else c(cmp$lo, cmp$hi)
  best <- 0
  out <- NULL
  for (j in seq_along(cmp$levels)) {
    l <- cmp$levels[j]
    v <- gap(spread(a$p[[l]]), spread(a$q[[l]]), spread(b$p[[l]]),
             spread(b$q[[l]]), cmp$signs[j])
    v[lower.tri(v, diag = TRUE)] <- -Inf
    if (max(v) > best) {
      best <- max(v)
      pos <- which(v == best, arr.ind = TRUE)[1L, ]
      where <- list(
        direction = paste0(if (length(a$p) > 2L && !unordered) "D = " else "d = ",
                           d_label(l)),
        y_lower = if (pos[1L] == 1L) -Inf else y_grid[pos[1L] - 1L],
        y_upper = y_grid[pos[2L] - 1L]
      )
      out <- if (unordered) {
        from_to <- if (cmp$signs[j] < 0) ends else rev(ends)
        c(list(z_from = z_label(from_to[1L]), z_to = z_label(from_to[2L])), where)
      } else {
        c(list(z_low = z_label(ends[1L]), z_high = z_label(ends[2L])), where)
      }
    }
  }
  if (cmp$dominance) {
    last <- ncol(a$p[[1L]])
    cum <- function(x) cumsum(vapply(x, function(m) m[1L, last], numeric(1)))
    v <- gap(cum(a$p), cum(a$q), cum(b$p), cum(b$q), -1)[-length(a$p)]
    if (max(v) > best) {
      out <- list(z_low = z_label(ends[1L]), z_high = z_label(ends[2L]),
                  direction = paste0("D <= ", d_label(which.max(v))),
                  y_lower = NA_real_, y_upper = NA_real_, marginal = TRUE)
    }
  }
  out
}

# Fewer than five rows stop; an effective size below 30 warns.
warn_small_cells <- function(n_rows, n_eff) {
  if (min(n_rows) < 5L) {
    cli::cli_abort(c(
      "Smallest Z cell has {min(n_rows)} observations; bootstrap is unreliable.",
      i = "Consider pooling neighbouring Z levels or collecting more data."
    ))
  }
  if (min(n_eff) < 30) {
    size <- format(min(n_eff), digits = 3)
    cli::cli_warn(c(
      "Smallest Z cell has {size} {if (min(n_rows) > min(n_eff) + 0.5) 'effective ' else ''}observations (< 30).",
      i = "The test has little power at this cell size, so a non-rejection says little."
    ))
  }
  invisible()
}
