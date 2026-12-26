# iv_mw(x = ) with several covariates reduced to the fitted probability of the
# instrument. The instrument and the outcome both depend on all four, so the
# unconditional test (kitagawa) is not valid here. Reference code, 200 draws.
# viol: the instrument moves the outcome of always-takers.
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])))
source(file.path(here, "runner.R")); source(file.path(here, "mw_common.R")); source(file.path(here, "kitagawa_common.R"))
designs <- expand.grid(share = c(.5, .15), n = c(500, 2000), first_stage = c("none", "strong"), viol = 0, stringsAsFactors = FALSE)
designs <- rbind(designs, data.frame(share = .5, n = c(500, 2000), first_stage = "strong", viol = 1.5))
one <- function(v) {
  n <- v$n; X <- cbind(rnorm(n), rnorm(n), rbinom(n, 1, .3), rbinom(n, 1, .5))
  z <- rbinom(n, 1, plogis(qlogis(v$share) + X %*% c(.6, -.4, 1, -.5) - .05))
  ty <- sample(3L, n, TRUE, if (v$first_stage == "none") c(.5, .5, 0) else c(.35, .35, .3)); d <- ifelse(ty == 1, 1, ifelse(ty == 2, 0, z))
  y <- c(.3, 0, 4)[ty] + .3 * d + drop(X %*% c(.7, .5, .8, -.6)) + rnorm(n) + v$viol * z * (ty == 1)
  e <- fitted(glm(z ~ X, family = binomial))
  c(index = p_both(setup_mw(y, as.integer(d), z, e, 15, 6, 3, TRUE), d_redraw, k = kap(n))[2, 2], kitagawa = p_pooled(y, as.integer(d), z)[["new"]])
}
run_designs("mw_index", designs, one, reps = 500, seed = 8e6)
