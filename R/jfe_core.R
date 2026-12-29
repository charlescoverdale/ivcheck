# Computation for iv_testjfe(). Not exported.
#
# Model. y_i = phi(P_j) + x_i'gamma + e_i for a case i of judge j, where P_j
# holds the judge's treatment propensities. The null is that phi has the
# assumed form, so that judge dummies add nothing. Let Z be the dummies, W the
# weights, and Z~ the residuals of Z from the W-weighted regression on (1, x).
# The moments are g(b) = Z~'W (y - fit(b)), and the statistic is
#   T = min over b of g(b)' S^- g(b),  S = Var(g),
# with rank(Z~) - length(b) degrees of freedom. rank(Z~) is K - 1 less the
# number of judge contrasts that x absorbs (court dummies, for example).
#
# basis_order = 1. fit(b) = D b, so g(b) is a sum of Z~_i w_i (y_i - D_i b),
# the estimated propensities need no correction, and S = s^2 Z~'W^2 Z~. With
# equal weights this is the Sargan statistic of two-stage least squares with
# judge dummies as instruments and x as controls. Without x it equals
#   min over a, b of sum_j n_eff_j (mu_j - a - P_j b)^2 / s^2,
# because the K judge moments and the free intercept a leave the same
# K - 1 combinations.
#
# basis_order = m > 1. fit(b) = sum_k b_k p_j^k with p_j estimated. By the
# delta method (Frandsen, Lefgren and Leslie 2023, online appendix, Theorem 4),
#   mu_j - phi(p^_j) = mean of e_i - phi'(p_j) v_i over judge j, v_i = d_i - p_j,
# so the residual whose variance counts is u_i = y_i - phi'(p_j) d_i, with the
# slope at the judge's own propensity. (d_i^k = d_i for a 0/1 treatment, so
# subtracting phi(d_i) would use the slope phi(1) - phi(0) for every judge.)
# Var(u_i) depends on the judge. Under exclusion and monotonicity the law of
# (y, d) for a judge depends on the judge only through p_j, so the variance is
# a function of p_j. It is fitted as a polynomial in p_j of the same order.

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

# Z~'W^2 Z~, for `x` supplied.
jfe_gram <- function(set) {
  f <- set$by_judge(set$w^1.5 * set$q)
  s <- -tcrossprod(f, set$b)
  s <- s + t(s) + set$b %*% tcrossprod(crossprod(set$q * sqrt(set$w)), set$b)
  diag(s) <- diag(s) + set$w2_j
  s
}

# Variance of the moments for basis_order > 1 with x. Row i contributes
#   w_i (z~_i u_i + a_i v_i),  a_i = phi'(p_j) z~_i - J (e_j / n_j - L x_i),
# where J is the derivative of the fitted moments in the K propensities and
# e_j / n_j - L x_i is the weight of row i in them, given that they are judge
# coefficients net of x. a_i is zero unless x varies within judges. `cov_j`
# holds Var(u), Cov(u, v) and Var(v) for each judge.
jfe_variance <- function(set, slope, cov_j) {
  j <- set$judge
  s <- matrix(0, set$K, set$K)
  jac <- jfe_jacobian(set, slope)
  l11 <- sqrt(cov_j[, 1L])
  l21 <- cov_j[, 2L] / l11
  l22 <- sqrt(pmax(cov_j[, 3L] - l21^2, 0))
  rows <- which(set$w > 0)
  for (i in split(rows, ceiling(seq_along(rows) / 2000))) {
    w <- set$w[i]
    unit <- matrix(0, length(i), set$K)
    unit[cbind(seq_along(i), j[i])] <- 1
    z <- unit - tcrossprod(set$q[i, , drop = FALSE], set$b) / sqrt(w)
    a <- slope[j[i]] * z - tcrossprod(unit / set$n_j[j[i]], jac)
    if (ncol(set$qx) > 0L) {
      a <- a + tcrossprod(set$qx[i, , drop = FALSE], jac %*% set$x_load) / sqrt(w)
    }
    s <- s + crossprod(w * (z * l11[j[i]] + a * l21[j[i]])) +
      crossprod(w * a * l22[j[i]])
  }
  s
}

jfe_jacobian <- function(set, slope) {
  jac <- -tcrossprod(set$b)
  diag(jac) <- diag(jac) + set$n_j
  sweep(jac, 2L, slope, "*")
}
