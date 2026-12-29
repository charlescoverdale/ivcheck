# Computation for iv_testjfe(). Not exported.
#
# Model. y_i = phi(P_j) + x_i'gamma + e_i for a case i of judge j, where P_j
# holds the judge's treatment propensities. The null is that phi has the
# assumed form, so that judge dummies add nothing. Let Z be the dummies, W the
# weights, and Z~ the residuals of Z from the W-weighted regression on (1, x).
# The moments are g(b) = Z~'W (y - fit(b)), and the statistic is
#   T = g(b)' S^- g(b),  S = s^2 Z~'W^2 Z~,
# at the b where g(b) is smallest relative to its noise (see jfe_slopes). That
# leaves rank(Z~) - length(b) combinations free. rank(Z~) is K - 1 less the
# number of judge contrasts that x absorbs (court dummies, for example).
#
# basis_order = 1. fit(b) = D b, so g(b) is a sum of Z~_i w_i (y_i - D_i b),
# the estimated propensities need no correction. With
# equal weights this is a Sargan statistic with judge dummies as instruments and
# x as controls. Without x it equals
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
# judge's own variance (see jfe_reference). Weighting by the inverse of the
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
  f <- set$by_judge(row / rw * set$q)
  s <- -tcrossprod(f, set$b)
  s <- s + t(s) + set$b %*% tcrossprod(crossprod(set$q * (sqrt(row) / rw)), set$b)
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

# Matrix N such that c'N c estimates the expected sum of squares of the noise in
# A g, for the residual `noise %*% c` and each judge's own variance.
jfe_noise <- function(set, a, noise, inflate) {
  size <- set$w^2 * jfe_size(set, a)
  own <- inflate[set$judge] > 0
  crossprod(noise * sqrt(ifelse(own, size * inflate[set$judge], 0))) +
    sum(size[!own]) * crossprod(noise * set$w) / sum(set$df_j)
}

# Which slopes to test at. Write the moments, net of the constant, as
# G c with c = (1, -b), and let N be the matrix of jfe_noise(). The slopes are those
# at which the moments are smallest relative to their noise,
#   lambda = min over c of  c'G'G c / c'N c.
# With equal variances that is limited information maximum likelihood, and lambda
# is the statistic of Anderson and Rubin (1949). Two-stage least squares takes the
# minimum of c'G'G c alone. If judges are weak it leans towards ordinary least
# squares, the moments at that slope are not centred on zero, and a valid
# instrument is rejected too often. Guggenberger, Kleibergen, Mavroeidis and Chen
# (2012) show that at the slopes of maximum likelihood the test keeps its size
# however weak the instruments are, if variances are equal. No proof covers
# unequal ones or basis_order > 1. data-raw/size-study/06_testjfe.R simulates them.
#
# At the minimum, G_D'g - lambda N_Du = 0 and lambda = g'g / c'N c. So g is
# orthogonal to fit = G_D - g N_uD / c'N c: the first stage, cleared of the part
# that moves with the noise in g. The reference takes out `fit`, and not G_D.
jfe_slopes <- function(g, n) {
  c <- jfe_smallest(crossprod(g), n)$at
  c <- c / c[1L]
  gc <- as.numeric(g %*% c)
  nc <- as.numeric(n %*% c)
  fit <- g[, -1L, drop = FALSE]
  if (sum(c * nc) > 0) fit <- fit - outer(gc, nc[-1L] / sum(c * nc))
  list(slopes = -c[-1L], fit = fit, ratio = sum(gc^2) / sum(c * nc))
}

# The smallest value of c'q c / c'n c, and a c that attains it
jfe_smallest <- function(q, n) {
  # A treatment that never varies within a judge has no noise. The Cholesky factor
  # does not exist then, so add a trace of the moments.
  size <- diag(q) + diag(n)
  scale <- 1 / sqrt(ifelse(size > 0, size, 1))
  root <- chol(n * outer(scale, scale) + diag(1e-12, ncol(n)))
  half <- backsolve(root, t(backsolve(root, q * outer(scale, scale), transpose = TRUE)),
                    transpose = TRUE)
  e <- eigen(half, symmetric = TRUE)
  list(value = max(e$values[ncol(n)], 0),
       at = backsolve(root, e$vectors[, ncol(n)]) * scale)
}

# Reference distribution of the sum of squares Q = |A g|^2, where A whitens the
# moments g for equal variances and takes out the fit. Under the null A g is
# close to normal with variance V = A Var(g) A', so Q is a weighted sum of
# chi-squared variables with one degree of freedom, and the weights are the
# eigenvalues of V. They are equal if every case has the same variance, and
# then Q / sigma^2 is chi-squared. If judges differ they are not. Box (1954)
# matches the first two moments: Q / tr(V) is close to F with
#   df1 = tr(V)^2 / tr(V V),   df2 = tr(V)^2 / sum_j t_j^2 / nu_j,
# where t_j is judge j's part of the trace and nu_j its degrees of freedom.
# Var(g) adds up the squared contributions of the cases, so it asks for nothing
# about how the variance differs between judges or courts.
jfe_reference <- function(set, a, fit, u, e_d, slope, inflate) {
  j <- set$judge
  w <- set$w
  pooled <- sum(w^2 * u^2) / sum(set$df_j)
  row <- ifelse(inflate[j] > 0, w^2 * u^2 * inflate[j], w^2 * pooled)
  q <- orthonormal(fit)
  a <- a - q %*% crossprod(q, a)
  if (is.null(set[["q"]]) || is.null(slope)) {
    v <- if (is.null(set[["q"]])) a %*% (set$by_judge(row)[, 1L] * t(a)) else
      a %*% tcrossprod(jfe_gram(set, row), a)
    part <- set$by_judge(row * jfe_size(set, a))[, 1L]
  } else {
    noise <- jfe_variance(set, a, slope, u, as.numeric(e_d), inflate, pooled)
    v <- noise$v
    part <- noise$part
  }
  trace <- sum(diag(v))
  nu <- pmax(set$n_j^2 / set$w2_j - 1, 1)
  # The square of an estimated variance is too large on average, by a factor
  # 1 + 2 / nu for normal noise. Left alone it makes equal variances look
  # unequal when judges have few cases. The square is at least trace^2 / rank.
  rank <- qr(a, tol = 1e-7)$rank
  square <- max(sum(v^2) - sum(part^2 * 2 / (nu + 2)), trace^2 / rank)
  list(trace = trace, df = c(trace^2 / square, trace^2 / sum(part^2 / nu)))
}

# The same for basis_order > 1 with x. Row i contributes
#   w_i (z~_i u_i + a_i v_i),  a_i = phi'(p_j) z~_i - J (e_j / n_j - L x_i),
# where J is the derivative of the fitted moments in the K propensities and
# e_j / n_j - L x_i is the weight of row i in them, given that they are judge
# coefficients net of x. a_i is zero unless x varies within judges.
jfe_variance <- function(set, a_mat, slope, u, v, inflate, pooled) {
  j <- set$judge
  s <- matrix(0, nrow(a_mat), nrow(a_mat))
  part <- numeric(length(j))
  jac <- jfe_jacobian(set, slope)
  scale <- sqrt(inflate[j])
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
    one <- w * scale[i] * (z * u[i] + a * v[i])
    single <- scale[i] == 0
    if (any(single)) one[single, ] <- (w * sqrt(pooled) * z)[single, ]
    one <- tcrossprod(one, a_mat)
    s <- s + crossprod(one)
    part[i] <- rowSums(one^2)
  }
  list(v = s, part = set$by_judge(part)[, 1L])
}

jfe_jacobian <- function(set, slope) {
  jac <- -tcrossprod(set$b)
  diag(jac) <- diag(jac) + set$n_j
  sweep(jac, 2L, slope, "*")
}
