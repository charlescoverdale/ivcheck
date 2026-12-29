# Numbers about iv_mw() given a covariate, and about iv_testjfe(), that the
# paper and slides quote.
#
# Reads the results of data-raw/size-study/04_mw_size.R, 05_mw_power.R and
# 06_testjfe.R and writes paper/study_stats.rds. Run those first
# (data-raw/size-study/run_all.sh),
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

# iv_testjfe(): designs with unequal variances or few cases, then the others
judges <- read("testjfe")
judges <- judges[!vapply(judges, function(r) r$design$viol > 0, NA)]
q <- do.call(rbind, lapply(judges, function(r) cbind(
  r$design[c("order", "sd", "spread")], reject = rate(r$p["p", ]), pooled = rate(r$p["pooled", ]), reps = ncol(r$p))))
label <- c(
  "rates 6% big, 40% small" = "Outcome in 6\\% of cases in big courts, 40\\% in small ones",
  "rates 6% and 40%, weights" = "The same, with uneven survey weights",
  "rates 15% big, 40% small" = "15\\% in big courts, 40\\% in small ones",
  "rates 30% everywhere" = "30\\% in all courts",
  "rates 40% big, 6% small" = "40\\% in big courts, 6\\% in small ones",
  "rates 5% to 50%, equal courts" = "Ten courts of the same size, 5 to 50\\%",
  "sd 1 big, 2 small" = "Normal outcome, twice the spread in small courts",
  "sd 1 big, 2 small, 20 cases" = "The same, judges with 200 or 20 cases",
  "gains vary, 400 to 50 cases" = "Gains differ between people, judges with 400 to 50 cases",
  "gains vary, 1000 to 50 cases" = "The same, 1,000 to 50 cases",
  "40 judges of 50" = "40 judges of 50 cases, normal outcome",
  "100 judges of 5" = "100 judges of 5 cases", "100 judges of 3" = "100 judges of 3 cases", "100 judges of 2" = "100 judges of 2 cases",
  "3 judges of 50" = "3 judges of 50 cases", "lognormal" = "Lognormal outcome, 20 judges of 100 cases",
  "2% outcome, 50 cases" = "Outcome in 2\\% of cases, 40 judges of 50", "2% outcome, 20 to 400 cases" = "The same, 20 to 400 cases")
uneven <- q[q$spread != "equal", ]
uneven <- uneven[match(names(label), uneven$spread), ]
stopifnot(!anyNA(uneven$reject), nrow(uneven) == sum(q$spread != "equal"), all(uneven$reps == 2000))
more <- q[q$spread == "equal", ]
stopifnot(all(more$reps == 1000))
jfe_rows <- sprintf("%s & %s & %s \\\\", label, pct(uneven$reject), pct(uneven$pooled))

saveRDS(list(
  mw_n = nrow(d), mw_reps = d$reps[1], mw_max = max(d$reject), mw_table = d,
  mw_rows = paste(rows, collapse = "\n"),
  power_reps = p$reps[1], power_table = p,
  power_rows = paste(power_rows, collapse = "\n"),
  jfe_rows = paste(jfe_rows, collapse = "\n"), jfe_table = uneven, jfe_more = more,
  jfe_max = max(uneven$reject), jfe_pooled_max = max(uneven$pooled)
), "paper/study_stats.rds")
cat(nrow(d), "designs, highest rate", max(d$reject), "\n")
cat(nrow(uneven), "judge designs, highest rate", max(uneven$reject), "against", max(uneven$pooled), "\n")
print(more[order(-more$reject), ][1:8, ])
