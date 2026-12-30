# Size of iv_kitagawa() when the survey drew people by their outcome and the weights
# undo that exactly. Always-takers and never-takers bind; compliers' outcomes lie
# elsewhere. The instrument is valid. Share rejected at 5%, 199 draws. This is the
# script behind the paragraph on uneven weights in ?iv_kitagawa.
# Only always-takers and never-takers have uneven weights, unless everyone = TRUE: each
# 100 of them tell as much as 37 (exp(-1)) with equal weights, and 100 rows of the
# whole cell as much as 49 (1 / (0.4 + 0.6 * exp(1))).
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
source(file.path(here, "runner.R")); source(file.path(here, "package_build.R"))
g <- function(...) expand.grid(..., stringsAsFactors = FALSE)
designs <- rbind(
  # small: rows in the cell with z = 1. cells: where the outcome decides who is drawn.
  # s: how strongly. linked = FALSE has weights as uneven that say nothing of the outcome
  # within the two groups, but are 1 for compliers, whose outcomes differ. everyone = TRUE
  # has them for all rows alike, so that they say nothing of the outcome at all
  g(small = c(60, 150, 300), n = 600, s = 1, cells = c("one", "both"), linked = TRUE, reps = 1000),
  g(small = c(60, 150, 300), n = 600, s = 0.5, cells = "one", linked = TRUE, reps = 500),
  g(small = c(60, 150, 300), n = 600, s = 1, cells = "one", linked = FALSE, reps = 500),
  g(small = 1500, n = 3000, s = 1, cells = c("one", "both"), linked = TRUE, reps = 400))
designs$everyone <- FALSE
designs <- rbind(designs, g(small = c(60, 150, 300), n = 600, s = 1, cells = "one", linked = FALSE,
                            reps = 1000, everyone = TRUE))
one <- function(v) {
  n <- v$n; z <- as.integer(seq_len(n) <= v$small)
  type <- sample(3, n, TRUE, c(.4, .3, .3))               # complier, always-taker, never-taker
  d <- ifelse(type == 1, z, as.integer(type == 2))
  k <- v$s * (v$cells == "both" | z == 1) * (v$everyone | type != 1)
  drawn <- rnorm(n, k); w <- exp(-k * drawn + k^2 / 2)    # drawn with a shifted mean; the weight undoes it
  y <- if (v$linked) drawn else rnorm(n)
  y[type == 1] <- rnorm(sum(type == 1), 12)
  suppressWarnings(c(p = iv_kitagawa(y, d, z, weights = w, n_boot = 199, parallel = FALSE)$p_value))
}
run_designs(paste0("outcome_weights", build), designs, one, reps = 400, seed = 11e6)
if (Sys.getenv("SIZE_SHOW") != "") print(collect(paste0("outcome_weights", build)), row.names = FALSE)
