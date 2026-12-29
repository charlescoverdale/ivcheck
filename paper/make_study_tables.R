# Numbers about iv_mw() given a covariate that the paper and slides quote.
#
# Reads the results of data-raw/size-study/04_mw_size.R and 05_mw_power.R and
# writes paper/study_stats.rds. Run those first (data-raw/size-study/run_all.sh),
# then, from the package root:
#   Rscript paper/make_study_tables.R <folder with the results>

results <- commandArgs(TRUE)[1]
if (is.na(results)) results <- "data-raw/size-study/results"

read <- function(name) lapply(list.files(file.path(results, name), full.names = TRUE), readRDS)
rate <- function(p) mean(p < 0.05)
pct <- function(x) paste0(formatC(100 * x, format = "f", digits = 1), "\\%")

size <- read("mw_size")
d <- do.call(rbind, lapply(size, function(r) cbind(r$design, reject = rate(r$p), reps = length(r$p))))
stopifnot(length(unique(d$reps)) == 1)
group <- ifelse(d$kind == "hard", ifelse(d$conf %in% c("few", "ages"), "Jumps or a few values of $x$",
           ifelse(d$conf %in% c("wave", "wave6"), "Four or eight cycles in $x$", "Instrument almost determined by $x$, or a skewed $x$")),
         ifelse(d$kind == "covariates", "Four covariates, reduced to a fitted probability",
         ifelse(d$kind == "three", "Three instrument values",
         ifelse(d$outcome != "continuous", "Discrete, tied or binary outcome", "Continuous outcome, 5 to 50\\% at $Z = 1$"))))
order <- c("Continuous outcome, 5 to 50\\% at $Z = 1$", "Discrete, tied or binary outcome", "Three instrument values",
           "Four covariates, reduced to a fitted probability", "Jumps or a few values of $x$", "Four or eight cycles in $x$",
           "Instrument almost determined by $x$, or a skewed $x$")
stopifnot(setequal(group, order))
rows <- vapply(order, function(g) sprintf("%s & %d & %s \\\\", g, sum(group == g), pct(max(d$reject[group == g]))), "")

power <- read("mw_power")
p <- do.call(rbind, lapply(power, function(r) cbind(r$design, mw = rate(r$p["mw", ]), kitagawa = rate(r$p["kitagawa", ]), reps = ncol(r$p))))
show <- p[p$conf %in% c("0", "noise") & is.infinite(p$values), ]
show$label <- ifelse(show$conf == "noise", sprintf("%.1f, $x$ is noise", show$viol),
              ifelse(is.finite(show$where), sprintf("%.1f where $x < 0$", show$viol), sprintf("%.1f", show$viol)))
show <- show[order(show$conf == "noise", is.finite(show$where), show$viol, -show$share, show$n), ]
power_rows <- sprintf("%s & %s & %.1f & %s & %s \\\\", show$label, format(show$n, big.mark = ",", trim = TRUE), show$share, pct(show$mw), pct(show$kitagawa))

saveRDS(list(
  mw_n = nrow(d), mw_reps = d$reps[1], mw_max = max(d$reject), mw_table = d,
  mw_rows = paste(rows, collapse = "\n"),
  power_reps = p$reps[1], power_table = p,
  power_rows = paste(power_rows, collapse = "\n")
), "paper/study_stats.rds")
cat(nrow(d), "designs, highest rate", max(d$reject), "\n")
