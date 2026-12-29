# Replication script for the ivcheck R Journal paper.
#
# This script re-runs reduced-replication sanity checks of the paper's
# numerical claims (fast), then regenerates all six figures via
# paper/make_figures.R. The numbers in the paper come from the .rds files
# in this folder, saved by make_figures.R, make_size_study.R and
# make_study_tables.R. The checks below use fewer samples and print their
# result beside the saved one, so the two differ by simulation noise. The
# Card (1995) check has no such noise in its statistic, and stops if it
# differs.
#
# Required:
#   * ivcheck >= 0.1.4 (load via devtools::load_all(".") from package root)
#   * R >= 4.1.0
#   * ggplot2, showtext, pdftools
#
# Invoke from the package root:
#   Rscript paper/replicate.R
#
# Outputs:
#   paper/figures/*.pdf             all six figures (via make_figures.R)
#   paper/replicate_claims.txt      tabulated numerical claims

suppressPackageStartupMessages({
  library(ivcheck)
  library(ggplot2)
})

set.seed(1)  # global seed; each block re-seeds internally for reproducibility

saved <- function(name) readRDS(file.path("paper", paste0(name, ".rds")))

sink("paper/replicate_claims.txt", split = TRUE)

# =========================================================================
# Claim 1. With a valid instrument the iv_testjfe statistic follows
# chi^2_{K-2} if judges differ clearly. The test compares it with K-1 degrees
# of freedom. The paper uses 1000 samples; this uses 200.
# =========================================================================
cat("===== Claim 1: iv_testjfe null distribution vs chi^2_{K-2} =====\n")
K <- 20
n_sim <- 3000
n_reps <- 200
p_by_j <- 0.3 + 0.02 * seq_len(K)
stats_null <- numeric(n_reps)
rej <- 0
for (s in seq_len(n_reps)) {
  set.seed(10000 + s)
  judge <- sample.int(K, n_sim, replace = TRUE)
  d <- rbinom(n_sim, 1, p_by_j[judge])
  y <- rnorm(n_sim, mean = d)
  r <- iv_testjfe(y, d, judge, n_boot = 5, parallel = FALSE)
  stats_null[s] <- r$statistic
  if (r$p_value < 0.05) rej <- rej + 1
}
cat(sprintf("K = %d, N = %d, reps = %d\n", K, n_sim, n_reps))
cat(sprintf("Empirical mean: %.3f    (target chi^2_{%d} mean: %d)\n",
            mean(stats_null), K - 2, K - 2))
cat(sprintf("Empirical var:  %.3f    (target chi^2_{%d} var: %d)\n",
            var(stats_null), K - 2, 2 * (K - 2)))
cat(sprintf("Empirical 95th: %.3f    (chi^2_{%d} 95th percentile: %.3f)\n",
            quantile(stats_null, 0.95), K - 2, qchisq(0.95, K - 2)))
cat(sprintf("Empirical size: %.3f    (nominal: 0.050; at most %.3f in theory with %d degrees of freedom)\n",
            rej / n_reps, pchisq(qchisq(0.95, K - 1), K - 2, lower.tail = FALSE), K - 1))
s1 <- saved("null_stats")
cat(sprintf("In the paper:   mean %.2f, var %.2f, 95th %.2f, size %.3f\n",
            s1$mean_emp, s1$var_emp, s1$q95_emp, s1$size_asy))

# =========================================================================
# Claim 2. iv_kitagawa does not reject a valid instrument more than 5% of
# the time in 24 designs. The paper uses 500 samples a design; this uses 100.
# =========================================================================
cat("\n===== Claim 2: iv_kitagawa MC size across 24 configurations =====\n")
cfg <- expand.grid(
  n = c(300, 800, 2000),
  first_stage = c("balanced", "moderate", "card_like", "extreme"),
  z_balance = c("equal", "skewed"),
  stringsAsFactors = FALSE
)
cfg$size <- NA_real_
n_reps_size <- 100  # smaller for runtime; the manuscript uses 500 per cell
alpha <- 0.05
for (i in seq_len(nrow(cfg))) {
  p_low  <- switch(cfg$first_stage[i],
                   balanced = 0.5, moderate = 0.3,
                   card_like = 0.3, extreme = 0.1)
  p_high <- switch(cfg$first_stage[i],
                   balanced = 0.5, moderate = 0.7,
                   card_like = 0.4, extreme = 0.9)
  z_prob_1 <- if (cfg$z_balance[i] == "equal") 0.5 else 0.65
  rej <- 0
  for (r in seq_len(n_reps_size)) {
    set.seed(20000 + 1000 * i + r)
    z <- rbinom(cfg$n[i], 1, z_prob_1)
    d <- rbinom(cfg$n[i], 1, ifelse(z == 1, p_high, p_low))
    y <- rnorm(cfg$n[i], mean = d)
    out <- iv_kitagawa(y, d, z, n_boot = 99, parallel = FALSE)
    if (out$p_value < alpha) rej <- rej + 1
  }
  cfg$size[i] <- rej / n_reps_size
  cat(sprintf("  n=%4d  fs=%-10s  zb=%-6s  size=%.3f\n",
              cfg$n[i], cfg$first_stage[i], cfg$z_balance[i], cfg$size[i]))
}
cat(sprintf("\nMax size across all configs: %.3f (expected <= 0.05)\n",
            max(cfg$size)))
cat(sprintf("In the paper: %.3f\n", saved("size_stats")$max_size))

# =========================================================================
# Claim 3. iv_kitagawa power curve under direct D-Z interaction violation.
# Paper figure fig-power-curve.pdf shows rejection vs delta.
# =========================================================================
cat("\n===== Claim 3: iv_kitagawa power curve (N = 500) =====\n")
set.seed(30000)
n <- 500
z <- sample(0:1, n, replace = TRUE)
d <- rbinom(n, 1, 0.3 + 0.4 * z)
y <- rnorm(n, mean = d)
pc <- iv_power(y, d, z, method = "kitagawa", n_sims = 60,
               delta_grid = seq(0, 2, length.out = 5),
               n_boot = 99, parallel = FALSE)
print(pc)

# =========================================================================
# Claim 4. Card (1995): the table of results. The statistics do not depend
# on the bootstrap, so they must equal the saved ones.
# =========================================================================
cat("\n===== Claim 4: Card (1995) end-to-end =====\n")
data(card1995)
card1995$p_near <- fitted(glm(
  near_college ~ smsa + smsa66 + black + south + south66,
  family = binomial, data = card1995
))
s4 <- saved("card_stats")
card <- list(none = NULL, age = card1995$age, five = card1995$p_near)
for (k in names(card)) {
  set.seed(40000)
  r_card <- iv_mw(card1995$lwage, card1995$college, card1995$near_college,
                  x = card[[k]], n_boot = 500, parallel = FALSE)
  cat(sprintf("%-5s statistic %.3f (paper %.3f)  p-value %.3f (paper %.4f)\n",
              k, r_card$statistic, s4[[k]]$statistic,
              r_card$p_value, s4[[k]]$p))
  stopifnot(isTRUE(all.equal(r_card$statistic, s4[[k]]$statistic)))
}
cat("Binding event, no covariates:\n"); str(s4$none$binding)

# =========================================================================
# Claim 5. Without a covariate, iv_mw is iv_kitagawa.
# =========================================================================
cat("\n===== Claim 5: iv_kitagawa == iv_mw without covariates =====\n")
set.seed(50000)
z <- sample(0:1, 500, replace = TRUE)
d <- rbinom(500, 1, 0.3 + 0.4 * z)
y <- rnorm(500, mean = d)
set.seed(1); r_k  <- iv_kitagawa(y, d, z, n_boot = 100, parallel = FALSE)
set.seed(1); r_mw <- iv_mw(y, d, z, n_boot = 100, parallel = FALSE)
cat(sprintf("iv_kitagawa stat: %.6f\n", r_k$statistic))
cat(sprintf("iv_mw stat:       %.6f\n", r_mw$statistic))
cat(sprintf("Numerically equal: %s\n",
            all.equal(r_k$statistic, r_mw$statistic)))

# =========================================================================
# Claim 6. iv_mw given a covariate does not reject a valid instrument more
# than 5% of the time. One simple design, 100 samples; the paper has 137
# designs with 500 samples each, from data-raw/size-study.
# =========================================================================
cat("\n===== Claim 6: iv_mw size given a covariate =====\n")
rej <- 0
for (s in 1:100) {
  set.seed(60000 + s)
  x <- rnorm(500)
  z <- rbinom(500, 1, plogis(0.5 * x))
  d <- rbinom(500, 1, 0.3 + 0.4 * z)
  y <- rnorm(500, mean = d + 0.5 * x)
  rej <- rej + (iv_mw(y, d, z, x = x, n_boot = 200,
                      parallel = FALSE)$p_value < alpha)
}
cat(sprintf("Size: %.3f    (highest in the paper's designs: %.3f)\n",
            rej / 100, max(saved("study_stats")$mw_max)))

cat("\n===== Session information =====\n")
cat("R version: ", R.version.string, "\n", sep = "")
cat("Platform : ", R.version$platform, "\n", sep = "")
cat("OS       : ", Sys.info()["sysname"], " ", Sys.info()["release"], "\n",
    sep = "")
cat("Locale   : ", Sys.getlocale("LC_CTYPE"), "\n", sep = "")
cat("ivcheck  : ", as.character(utils::packageVersion("ivcheck")), "\n",
    sep = "")
cat("ggplot2  : ", as.character(utils::packageVersion("ggplot2")), "\n",
    sep = "")
cat("RNG      : ", paste(RNGkind(), collapse = " / "), "\n", sep = "")
cat("Sys.time : ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), "\n",
    sep = "")
cat("--- end session info ---\n")

sink()

# =========================================================================
# Regenerate the six figures referenced in the paper.
# =========================================================================
cat("\nRegenerating figures via paper/make_figures.R ...\n")
source("paper/make_figures.R")

cat("\n--- replication complete ---\n")
cat("Numerical claims:  paper/replicate_claims.txt\n")
cat("Figures:           paper/figures/*.pdf\n")
