# Shared by the iv_kitagawa() size and power scripts: designs, and wrappers
# round the reference code in kitagawa_ref.cpp.
Rcpp::sourceCpp(file.path(here, "kitagawa_ref.cpp"), cacheDir = Sys.getenv("SIZE_CACHE", tempdir()))

prep <- function(y, d, z, G = 50) {
  u <- sort(unique(y))
  g <- if (length(u) <= G) u else sort(unique(quantile(y, seq(0, 1, length.out = G), names = FALSE)))
  lev <- sort(unique(z)); p <- vapply(lev, function(k) mean(d[z == k]), 0)
  list(bin = findInterval(y, g, left.open = TRUE) + 1L, cell = match(z, lev[order(p)]), G = length(g), K = length(lev))
}
# Combine pairs: for each pair keep the direction with the larger p-value (the
# estimated first-stage order on a tie), then take the largest statistic.
combine <- function(m, both = TRUE) {
  P <- colMeans(sweep(m[-1, , drop = FALSE], 2, m[1, ] - 1e-12, ">="))
  k <- seq(1, ncol(m), 2); if (both) k <- k + (P[k + 1] > P[k])
  s <- do.call(pmax, lapply(k, function(j) m[, j])); c(stat = s[1], p = mean(s[-1] >= s[1] - 1e-12))
}
p_new <- function(y, d, z, B, xi = 0.15, w = rep(1, length(y)), both = TRUE, ...) {
  a <- prep(y, d, z); combine(kit_pooled(a$bin, as.integer(d), a$cell, w, a$G, max(d), a$K, xi, B, ...), both)
}
# The same for two cells and a binary treatment, only for "is p < 0.05?": 200
# draws, stopping once 10 in the first direction rule that out for both.
p_pooled <- function(y, d, z, xi = 0.15) {
  b <- prep(y, d, z); k <- c(0, 0); m <- 0
  repeat {
    s <- kit_pooled(b$bin, d, b$cell, rep(1, length(y)), b$G, 1, 2, xi, 40); m <- m + 40
    k <- k + colSums(sweep(s[-1, ], 2, s[1, ] - 1e-12, ">=")); if (k[1] >= 10 || m == 200) break
  }
  low <- 0.05 * (k[1] >= 10); c(one_way = max(k[1] / m, low), new = max(k / m, low))
}
p_old <- function(y, d, z, B, xi = 0.15) {
  a <- prep(y, d, z); s <- kit_old(a$bin, as.integer(d), a$cell, rep(1, length(y)), a$G, xi, B)
  c(stat = s[1], p = mean(s[-1] >= s[1]))
}

# Valid designs. Latent outcome by type: always-taker, never-taker, complier.
# "none": the instrument moves nobody. "weak": 5% compliers.
# "strong": 30% compliers whose outcomes lie far above everyone else's
# (selection), which leaves the most inequalities binding.
draw_z <- function(n, q) repeat { z <- rbinom(n, 1, q); if (min(sum(z), n - sum(z)) >= 5) return(z) }
outcome <- function(l, type) switch(type,
  continuous = l,
  discrete = pmin(pmax(round(l + 2), 0), 6),   # seven values
  tied = pmax(0, l - 0.5))                     # about 60% exact zeros
draw_valid <- function(n, q, fs, type, viol = 0, side = "upper") {
  z <- draw_z(n, q)
  sh <- switch(fs, none = c(.5, .5, 0), weak = c(.45, .5, .05), strong = c(.35, .35, .3))
  ty <- sample(3L, n, TRUE, sh); d <- ifelse(ty == 1, 1L, ifelse(ty == 2, 0L, z))
  l <- c(0.3, 0, 4)[ty] + 0.3 * d + rnorm(n)
  # violation: Z moves the outcome of always-takers directly
  l <- l + viol * z * (ty == 1)
  list(y = outcome(l, type), d = as.integer(d), z = z)
}
