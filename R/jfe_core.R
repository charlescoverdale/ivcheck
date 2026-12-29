# Computation for iv_testjfe(). Not exported.
#
# Model. y_i = phi(P_j) + x_i'gamma + e_i for a case i of judge j, where P_j
# holds the judge's treatment propensities. The null is that phi has the
# assumed form, so that judge dummies add nothing. Let Z be the dummies, W the
# weights, and Z~ the residuals of Z from the W-weighted regression on (1, x).
# The moments are g(b) = Z~'W (y - fit(b)), and the statistic is
#   T = g(b)' S^- g(b),  S = s^2 Z~'W^2 Z~,
# at the b with the largest p-value (see jfe_search). rank(Z~) is K - 1 less the
# number of judge contrasts that x absorbs (court dummies, for example).
#
# basis_order = 1. fit(b) = D b, so g(b) is a sum of Z~_i w_i (y_i - D_i b),
# the estimated propensities need no correction. With
# equal weights this is a Sargan statistic, but for the slope, with judge dummies
# as instruments and x as controls. Without x it equals
#   min over a of sum_j n_eff_j (mu_j - a - P_j b)^2 / s^2,
# because the K judge moments and the free intercept a leave the same
# K - 1 combinations.
#
# basis_order = m > 1. fit(b) = sum_k b_k p_j^k with p_j estimated. By the
# delta method (Frandsen, Lefgren and Leslie 2023, online appendix, Theorem 4),
#   mu_j - phi(p^_j) = mean of e_i - phi'(p_j) v_i over judge j, v_i = d_i - p_j,
# so the residual whose variance counts is u_i = y_i - phi'(p_j) d_i, with the
# slope at the judge's own propensity. (d_i^k = d_i for a 0/1 treatment, so
# subtracting phi(d_i) would use the slope phi(1) - phi(0) for every judge.)
#
# Variance. The moments are weighted as if every case had the same variance.
# That costs some power if it is not so, but no validity: the p-value uses each
# judge's own variance, and is not below the one with a pooled variance (see jfe_terms). Weighting by the inverse of the
# estimated variances instead rejects too often when judges have few cases or
# rare outcomes, because a judge whose mean is low by chance then also looks
# precise.

# Weighted sums by judge, and the regressions on (1, x) and on (Z, x).
jfe_setup <- function(judge, n_judges, w, x = NULL) {
  by_judge <- function(m) {
    s <- rowsum(as.matrix(m), judge, reorder = TRUE)
    unname(s)
  }
  rw <- sqrt(w)
  n_j <- by_judge(w)[, 1L]
  out <- list(judge = judge, K = n_judges, w = w, n_j = n_j,
              w2_j = by_judge(w^2)[, 1L], by_judge = by_judge,
              means = function(m) by_judge(w * m) / n_j)
  # q: orthonormal basis of (1, x); qx: of x within judges. Both for rows
  # multiplied by sqrt(w).
  if (is.null(x)) {
    out$rank <- n_judges - 1L
    qx <- matrix(0, length(w), 0L)
  } else {
    q <- orthonormal(rw * cbind(1, x))
    x_mean <- out$means(x)
    within <- qr(rw * (x - x_mean[judge, , drop = FALSE]), tol = 1e-7)
    used <- within$pivot[seq_len(within$rank)]
    qx <- if (within$rank > 0L) qr.Q(within)[, seq_len(within$rank), drop = FALSE] else
      matrix(0, length(w), 0L)
    out$q <- q
    out$b <- by_judge(rw * q)
    out$rank <- n_judges + ncol(qx) - ncol(q)
    # Judge means of x about the overall mean, in the coordinates of qx.
    if (ncol(qx) > 0L) {
      centred <- sweep(x_mean, 2L, colSums(w * x) / sum(w))[, used, drop = FALSE]
      out$x_load <- t(backsolve(qr.R(within)[seq_along(used), seq_along(used), drop = FALSE],
                                t(centred), transpose = TRUE))
    }
  }
  out$qx <- qx
  # Residual of m on (Z, x), row by row.
  out$within <- function(m) {
    m <- as.matrix(m)
    r <- m - out$means(m)[judge, , drop = FALSE]
    if (ncol(qx) > 0L) r <- r - qx %*% crossprod(qx, rw * r) / ifelse(rw > 0, rw, 1)
    r
  }
  # Z~'W m
  out$moments <- function(m) {
    m <- as.matrix(m)
    s <- by_judge(w * m)
    if (is.null(x)) s else s - out$b %*% crossprod(out$q, rw * m)
  }
  # Expected sum over judge j of w^2 r^2, over the residual variance, for a
  # residual r on (Z, x): the diagonal of W (I - H) W (I - H), H the projection.
  leverage <- w / n_j[judge] + rowSums(qx^2)
  spread <- w * out$w2_j[judge] / n_j[judge]^2
  if (ncol(qx) > 0L) {
    cross <- by_judge(w * rw * qx) / n_j
    spread <- spread + 2 * rw * rowSums(cross[judge, , drop = FALSE] * qx) +
      rowSums((qx %*% crossprod(qx * rw)) * qx)
  }
  out$df_j <- by_judge(w^2 * (1 - 2 * leverage) + w * spread)[, 1L]
  out
}

orthonormal <- function(m) {
  f <- qr(m, tol = 1e-7)
  qr.Q(f)[, seq_len(f$rank), drop = FALSE]
}

# Matrix A with A S A' = identity on the space of Z~, from the K x K matrix S.
jfe_whiten <- function(s, w2_j, rank) {
  scale <- 1 / sqrt(w2_j)
  e <- eigen(s * outer(scale, scale), symmetric = TRUE)
  keep <- seq_len(rank)
  t(e$vectors[, keep, drop = FALSE]) * outer(1 / sqrt(e$values[keep]), scale)
}

# Z~'diag(row) Z~, for `x` supplied. With `row` = w^2 it is the variance of the
# moments when every case has unit variance.
jfe_gram <- function(set, row = set$w^2) {
  rw <- ifelse(set$w > 0, sqrt(set$w), 1)
  qw <- set$q / rw
  s <- -tcrossprod(set$by_judge(row * qw), set$b)
  s <- s + t(s) + set$b %*% tcrossprod(crossprod(qw, row * qw), set$b)
  diag(s) <- diag(s) + set$by_judge(row)[, 1L]
  s
}

# What to multiply a judge's squared residuals by to undo their shrinkage: the
# sum of w^2 over the share of it that is expected to be left. A judge with one
# case has no residual, and is given the pooled variance instead.
jfe_inflation <- function(set) {
  usable <- set$df_j > 1e-8 * set$w2_j
  ifelse(usable, set$w2_j / set$df_j, 0)
}

# |A z~_i|^2 for each case i, for a matrix A that acts on the K moments
jfe_size <- function(set, a) {
  own <- colSums(a^2)[set$judge]
  if (is.null(set[["q"]])) return(own)   # `$` would match qx
  # From the parts of z~_i = 1_j - b q_i / sqrt(w_i)
  ab <- a %*% set$b
  qw <- set$q / ifelse(set$w > 0, sqrt(set$w), 1)
  own - 2 * rowSums(crossprod(a, ab)[set$judge, , drop = FALSE] * qw) +
    rowSums((qw %*% crossprod(ab)) * qw)
}

# Reference distribution. Let A whiten the moments for equal variances. At slopes b
# the statistic is Q = |A g(b)|^2. If b are the true slopes, A g(b) is close to
# normal with mean zero and variance V = A Var(g) A', so Q is a weighted sum of
# chi-squared variables with one degree of freedom, and the weights are the
# eigenvalues of V. They are equal if every case has the same variance, and then
# Q / sigma^2 is chi-squared. If judges differ they are not. Box (1954) matches the
# first two moments: Q / tr(V) is close to F with
#   df1 = tr(V)^2 / tr(V V),   df2 = tr(V)^2 / sum_j t_j^2 / nu_j,
# where t_j is judge j's part of the trace and nu_j its degrees of freedom.
# Var(g) adds up the squared contributions of the cases, so it asks for nothing
# about how the variance differs between judges or courts.
#
# With c = (1, -b), case i adds sum_k c_k r_ik to A g(b), one vector r_ik for the
# outcome and one for each fitted term. So Q and tr(V) are quadratic in c and tr(V V)
# is quartic. jfe_terms() works out the coefficients once, and jfe_at() puts any
# number of slopes through them. A pair (k, l) with k <= l is one coefficient.
#
# A judge's own variance can be far too small by chance. If 2 percent of people have the
# outcome, two judges with 20 cases in three see none of it. Their means then look
# exact, and valid instruments are rejected. So iv_testjfe() does all this a second time
# with `pool`, one variance for every case, and reports the larger of the two p-values.
# With one variance V is a multiple of the identity.
jfe_terms <- function(set, a, moments, noise, inflate, v = NULL, d_basis = NULL,
                      pool = FALSE) {
  if (pool) inflate <- 0 * inflate
  j <- set$judge
  q <- ncol(noise)
  pair <- which(upper.tri(diag(q), diag = TRUE), arr.ind = TRUE)
  own <- inflate[j] > 0
  pooled <- crossprod(noise * set$w) / sum(set$df_j)
  if (is.null(set[["q"]]) || is.null(d_basis)) {
    size <- jfe_size(set, a)
    each <- apply(pair, 1L, function(p) {
      row <- set$w^2 * ifelse(own, noise[, p[1L]] * noise[, p[2L]] * inflate[j],
                              pooled[p[1L], p[2L]])
      var <- if (is.null(set[["q"]])) a %*% (set$by_judge(row)[, 1L] * t(a)) else
        a %*% tcrossprod(jfe_gram(set, row), a)
      list(var = var, part = set$by_judge(row * size)[, 1L])
    }, simplify = FALSE)
  } else {
    each <- jfe_curve_terms(set, a, noise, inflate, v, d_basis, pair, pooled)
  }
  twice <- ifelse(pair[, 1L] == pair[, 2L], 1, 2)
  var <- vapply(each, function(e) as.numeric(e$var), numeric(nrow(a)^2))
  list(pair = pair, twice = twice, rank = qr(a, tol = 1e-7)$rank,
       q = crossprod(moments)[pair], trace = vapply(each, function(e) sum(diag(e$var)), 0),
       square = crossprod(matrix(var, ncol = nrow(pair))),
       part = matrix(vapply(each, function(e) e$part, numeric(set$K)), ncol = nrow(pair)),
       nu = if (pool) rep(Inf, set$K) else pmax(set$n_j^2 / set$w2_j - 1, 1),
       # Degrees of freedom of the one variance
       most = if (pool) max(sum(set$w2_j)^2 / sum(set$w^4) - set$K - ncol(set$qx), 1) else Inf)
}

# The same for basis_order > 1 with x. The fitted moments are Z~'W p^k at the
# estimated propensities, so case i adds
#   J_k (e_j / n_j - L x_i) v_i   to the k-th,
# where J_k is their derivative in the K propensities, v_i the residual of the
# treatment, and e_j / n_j - L x_i the weight of row i in the propensities, given that
# they are judge coefficients net of x.
jfe_curve_terms <- function(set, a_mat, noise, inflate, v, d_basis, pair, pooled) {
  j <- set$judge
  scale <- sqrt(inflate[j])
  jac <- -tcrossprod(set$b)
  diag(jac) <- diag(jac) + set$n_j
  jac <- lapply(seq_len(ncol(d_basis)), function(k) sweep(jac, 2L, d_basis[, k], "*"))
  var <- rep(list(matrix(0, nrow(a_mat), nrow(a_mat))), nrow(pair))
  part <- matrix(0, length(j), nrow(pair))
  rows <- which(set$w > 0)
  for (i in split(rows, ceiling(seq_along(rows) / 2000))) {
    w <- set$w[i]
    unit <- matrix(0, length(i), set$K)
    unit[cbind(seq_along(i), j[i])] <- 1
    z <- tcrossprod(unit - tcrossprod(set$q[i, , drop = FALSE], set$b) / sqrt(w), a_mat)
    in_p <- unit / set$n_j[j[i]]
    if (ncol(set$qx) > 0L) {
      in_p <- in_p - tcrossprod(set$qx[i, , drop = FALSE], set$x_load) / sqrt(w)
    }
    r <- c(list(w * scale[i] * noise[i, 1L] * z), lapply(jac, function(m) {
      w * scale[i] * v[i] * tcrossprod(in_p, a_mat %*% m)
    }))
    single <- scale[i] == 0
    for (p in seq_len(nrow(pair))) {
      one <- r[[pair[p, 1L]]]
      two <- r[[pair[p, 2L]]]
      if (any(single)) {
        one[single, ] <- w[single] * z[single, ]
        two[single, ] <- pooled[pair[p, 1L], pair[p, 2L]] * w[single] * z[single, ]
      }
      var[[p]] <- var[[p]] + crossprod(one, two)
      part[i, p] <- rowSums(one * two)
    }
  }
  lapply(seq_len(nrow(pair)), function(p) {
    list(var = (var[[p]] + t(var[[p]])) / 2, part = set$by_judge(part[, p])[, 1L])
  })
}

# Statistic, degrees of freedom and log p-value at each column of c
jfe_at <- function(terms, c) {
  c <- as.matrix(c)
  v <- terms$twice * c[terms$pair[, 1L], , drop = FALSE] * c[terms$pair[, 2L], , drop = FALSE]
  same <- terms$pair[, 1L] == terms$pair[, 2L]
  q <- pmax(colSums(terms$q * v), 0)
  trace <- pmax(colSums(terms$trace * v), 0)
  part <- terms$part %*% v
  # The square of an estimated variance is too large on average, by a factor
  # 1 + 2 / nu for normal noise. Left alone it makes equal variances look
  # unequal when judges have few cases. The square is at least trace^2 / rank.
  square <- pmax(colSums(v * (terms$square %*% v)) - colSums(part^2 * 2 / (terms$nu + 2)),
                 trace^2 / terms$rank)
  # Outcomes that the treatment explains without any noise leave rounding error only
  none <- trace <= 1e-13 * colSums((terms$trace * v)[same, , drop = FALSE])
  none_q <- q <= 1e-13 * colSums((terms$q * v)[same, , drop = FALSE])
  f <- ifelse(none, ifelse(none_q, 0, Inf), q / trace)
  df1 <- ifelse(none, terms$rank, trace^2 / square)
  df2 <- ifelse(none, Inf, pmin(trace^2 / colSums(part^2 / terms$nu), terms$most))
  log_p <- ifelse(none, ifelse(none_q, 0, -Inf),
                  stats::pf(f, df1, df2, lower.tail = FALSE, log.p = TRUE))
  list(f = f, trace = trace, df1 = df1, df2 = df2, log_p = log_p)
}

# The slopes with the largest p-value. The p-value at the true slopes is at or below
# 0.05 in 5 percent of samples if the instrument is valid (as far as the
# approximation above holds), and the largest cannot be below that one. So the test
# rejects at most 5 percent of the time, however weak the judges are and however the
# variances differ. The price is one degree of freedom for each slope. Taking the
# slope of two-stage least squares, or of maximum likelihood, and `rank` less
# one degrees of freedom does without that price, but the first rejects too often if
# judges are weak, and the second if they are weak and variances differ.
#
# `free` says which entries of c may differ from zero. Without the first, there is no
# outcome, and the answer is whether the propensities differ between judges.
jfe_search <- function(terms, free = seq_len(max(terms$pair))) {
  n_c <- max(terms$pair)
  full <- function(x) { m <- matrix(0, n_c, n_c); m[terms$pair] <- x; m + t(m) - diag(diag(m), n_c) }
  noise <- full(terms$trace)[free, free, drop = FALSE]
  size <- diag(noise)
  level <- diag(full(terms$q))[free]
  scale <- 1 / sqrt(ifelse(size > 0, size, ifelse(level > 0, level, 1)))
  noise <- noise * outer(scale, scale)
  # Directions on a sphere in coordinates where all have the same noise
  root <- chol(noise + diag(1e-12, length(free)))
  back <- matrix(0, n_c, length(free))
  back[free, ] <- scale * backsolve(root, diag(length(free)))
  log_p <- function(w) pmax(jfe_at(terms, back %*% w)$log_p, -1e300)
  quiet <- scale * eigen(noise, symmetric = TRUE)$vectors   # one may have no noise at all
  tries <- matrix(0, n_c, length(free))
  tries[free, ] <- quiet
  # Q over the noise is a quadratic form there. It is smallest along its last axis, and
  # if judges differ a lot it is small in a narrow window around that only. So look at
  # every scale from that axis outwards, and all round the sphere as well.
  axes <- eigen(crossprod(back, full(terms$q) %*% back), symmetric = TRUE)
  axes$vectors <- axes$vectors[, rev(seq_along(free)), drop = FALSE]
  width <- pmax(rev(axes$values) - min(axes$values), 0)
  out <- c(seq(0.1, 5, by = 0.1), 5 * 1.1^seq_len(max(1, ceiling(log(max(sqrt(width) / 5, 1.1), 1.1)))))
  if (length(free) == 2L) {
    at <- function(t) axes$vectors %*% rbind(cos(t), sin(t))
    near <- asin(pmin(out / max(sqrt(width[2L]), 1e-8), 1))
    angle <- sort(unique(c(0, near, -near, seq(-pi / 2, pi / 2, length.out = 181L)[-1L])))
    p <- log_p(at(angle))
    n <- length(angle)
    before <- c(angle[n] - pi, angle[-n])
    after <- c(angle[-1L], angle[1L] + pi)
    top <- which(p >= p[c(n, seq_len(n - 1L))] & p >= p[c(seq_len(n - 1L) + 1L, 1L)])
    for (i in utils::head(top[order(p[top], decreasing = TRUE)], 3L)) {
      o <- stats::optimize(function(t) log_p(at(t)), c(before[i], after[i]), maximum = TRUE,
                           tol = 1e-7 * (after[i] - before[i]))
      tries <- cbind(tries, back %*% cbind(at(o$maximum), at(angle[i])))
    }
  } else if (length(free) > 2L) {
    # Coordinates in which that window is about as wide in every direction
    squeeze <- axes$vectors %*% diag(1 / sqrt(1 + width))
    round <- jfe_directions(length(free), 500L)
    x <- cbind(diag(length(free)), round, sqrt(1 + width) * round)
    for (i in utils::head(order(log_p(squeeze %*% x), decreasing = TRUE), 3L)) {
      start <- x[, i] / sqrt(sum(x[, i]^2))
      o <- stats::optim(start, function(x) -log_p(squeeze %*% x), method = "BFGS",
                        control = list(reltol = 1e-12))
      tries <- cbind(tries, back %*% squeeze %*% cbind(o$par, start))
    }
  }
  tries <- unname(tries)
  best <- jfe_at(terms, tries)
  i <- which.max(best$log_p)
  c(list(c = tries[, i]), lapply(best, `[`, i))
}

# n directions spread over a sphere, the same every time: the points of a Halton
# sequence made normal
jfe_directions <- function(d, n) {
  primes <- c(2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71)
  halton <- function(base) {
    i <- seq_len(n); f <- 1; out <- numeric(n)
    while (any(i > 0)) { f <- f / base; out <- out + f * (i %% base); i <- i %/% base }
    out
  }
  w <- t(stats::qnorm(vapply(primes[seq_len(d)], halton, numeric(n))))
  sweep(w, 2L, sqrt(colSums(w^2)), "/")
}
