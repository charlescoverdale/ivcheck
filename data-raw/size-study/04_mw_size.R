# Size of iv_mw(x = ): share of samples rejected at 5% with a valid instrument.
# 200 draws, everything else at its default.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
source(file.path(here, "runner.R")); source(file.path(here, "package_build.R")); source(file.path(here, "mw_designs.R"))
g <- function(..., conf = "1", outcome = "continuous", kind = "plain") expand.grid(..., conf = conf, outcome = outcome, kind = kind, stringsAsFactors = FALSE)
fs <- c("none", "weak", "strong")
designs <- rbind(
  g(share = c(.5, .35, .2, .1, .05), n = 500, first_stage = fs, conf = c("0", "1")),
  g(share = c(.5, .1, .05), n = 500, first_stage = fs, outcome = c("discrete", "tied", "binary")),
  g(share = c(.5, .1, .05), n = 2000, first_stage = fs),
  g(share = c(.5, .1), n = c(500, 2000), first_stage = fs, conf = "step"),
  g(share = .1, n = 500, first_stage = fs, kind = "three"),                      # three instrument values
  g(share = c(.5, .15), n = c(500, 2000), first_stage = c("none", "strong"), kind = "covariates"),
  g(share = NA, n = c(200, 500, 2000), first_stage = c("none", "strong"),
    conf = c("few", "ages", "wave", "wave6", "steep", "steep2", "skew", "index"), kind = "hard"))
one <- function(v) {
  n <- v$n
  a <- if (v$kind == "hard") draw_hard(n, v$conf, v$first_stage) else if (v$kind != "covariates") draw_x(n, v$share, v$first_stage, v$conf, v$outcome)
  if (v$kind == "three") { # the first cell split at random: compliers move from it to a third value
    h <- a$z == 0 & runif(n) < .15; a$z <- ifelse(a$z == 1, 2, h + 0)
  }
  if (v$kind == "covariates") { # four of them, reduced to the fitted probability of the instrument
    X <- cbind(rnorm(n), rnorm(n), rbinom(n, 1, .3), rbinom(n, 1, .5))
    z <- rbinom(n, 1, plogis(qlogis(v$share) + X %*% c(.6, -.4, 1, -.5) - .05))
    ty <- sample(3L, n, TRUE, if (v$first_stage == "none") c(.5, .5, 0) else c(.35, .35, .3)); d <- ifelse(ty == 1, 1, ifelse(ty == 2, 0, z))
    a <- list(y = c(.3, 0, 4)[ty] + .3 * d + drop(X %*% c(.7, .5, .8, -.6)) + rnorm(n), d = d, z = z, x = fitted(glm(z ~ X, family = binomial)))
  }
  c(p = suppressWarnings(iv_mw(a$y, a$d, a$z, a$x, n_boot = 200, parallel = FALSE))$p_value)
}
run_designs(paste0("mw_size", build), designs, one, reps = 500, seed = 1e7)
