# Numbers about iv_mw() given a covariate, and about iv_testjfe(), that the
# paper and slides quote.
#
# Reads the results of data-raw/size-study/04_mw_size.R, 05_mw_power.R,
# 06_testjfe.R and 08_testjfe_power.R and writes paper/study_stats.rds. Run those first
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

# iv_testjfe(): designs with unequal variances, few cases or weak judges, then the others
judges <- read("testjfe")
judges <- judges[!vapply(judges, function(r) r$design$viol > 0, NA)]
q <- do.call(rbind, lapply(judges, function(r) cbind(
  r$design[c("order", "sd", "spread")], reject = rate(r$p["p", ]), sargan = rate(r$p["sargan", ]), reps = ncol(r$p))))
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
  "2% outcome, 50 cases" = "Outcome in 2\\% of cases, 40 judges of 50", "2% outcome, 20 to 400 cases" = "The same, 20 to 400 cases",
  "2% outcome, one of 5000" = "The same, one judge of 5,000 cases and four of 20",
  "0.5% outcome, one of 5000" = "Outcome in 0.5\\% of cases, one judge of 5,000 and four of 100",
  "counts, 1% very large" = "Counts, 30 more in 1\\% of cases, one judge of 1,000 and four of 50",
  "spending, 1% very large" = "Spending, very large in 1\\% of cases, the same judges",
  "one judge of 5" = "19 judges of 200 cases, one of 5 with twice the spread",
  "weak, 100 judges of 50" = "100 judges of 50 cases", "weak, 100 judges of 50, rho 0.5" = "The same, correlation 0.5",
  "weak, 40 judges of 50" = "40 judges of 50 cases", "none, 40 judges of 50" = "The same, all judges treat 50\\%",
  "weak, 40 judges of 200" = "40 judges of 200 cases", "weak, courts" = "40 judges of 100 cases in ten courts",
  "weak, sd 1 and 4" = "40 judges of 50 cases, half with four times the spread",
  "weak, 200 calm and 20 wild" = "The same, 200 cases or 20 with four times the spread",
  "weak, 10% outcome" = "Outcome in 10\\% of cases, 40 judges of 50", "weak, 5 judges of 200" = "5 judges of 200 cases", "weak, 3 judges of 200" = "3 judges of 200 cases",
  "weak, 20 calm and 2 at 5" = "20 judges of 100 cases, two in a second court with 5 times the spread",
  "weak, 20 calm and 2 at 10" = "The same, 10 times the spread", "weak, 20 calm and 2 at 30" = "The same, 30 times the spread",
  "weak, 41 calm and 2 at 16" = "41 judges of 200 cases, two in a second court with 16 times the spread",
  "weak, 2 calm and 2 at 3" = "2 judges of 400 cases, two in a second court with 3 times the spread",
  "strong, 20 judges of 1000" = "20 judges of 1,000 cases who treat 20 to 70\\%")
uneven <- q[q$spread != "equal", ]
uneven <- uneven[match(names(label), uneven$spread), ]
stopifnot(!anyNA(uneven$reject), nrow(uneven) == sum(q$spread != "equal"), all(uneven$reps == 2000))
more <- q[q$spread == "equal", ]
stopifnot(all(more$reps == 1000))
uneven$weak <- grepl("^(weak|none|strong)", uneven$spread)
jfe_rows <- sprintf("%s & %s & %s \\\\", label, pct(uneven$reject), ifelse(is.na(uneven$sargan), "", pct(uneven$sargan)))

# Power as judges differ less. `f` is the mean first-stage F of each design.
strength <- do.call(rbind, lapply(read("testjfe_power"), function(r) cbind(r$design, f = mean(r$p["f", ]), power = rate(r$p["p", ]), reps = ncol(r$p))))
stopifnot(nrow(strength) == 50, all(strength$reps == 1000))

# The larger of two p-values: what it costs in power
price <- do.call(rbind, lapply(read("testjfe_price"), function(r) cbind(
  r$design, judge = rate(r$p["judge", ]), both = rate(apply(r$p, 2, max)), reps = ncol(r$p))))
stopifnot(nrow(price) == 10, all(price$reps == 1000))
# One judge with few cases and five times the spread
small <- do.call(rbind, lapply(read("testjfe_small"), function(r) cbind(r$design, reject = rate(as.numeric(r$p)), reps = length(r$p))))

saveRDS(list(
  jfe_price = price, jfe_small = small,
  mw_n = nrow(d), mw_reps = d$reps[1], mw_max = max(d$reject), mw_table = d,
  mw_rows = paste(rows, collapse = "\n"),
  power_reps = p$reps[1], power_table = p,
  power_rows = paste(power_rows, collapse = "\n"),
  jfe_rows = paste(jfe_rows[!uneven$weak], collapse = "\n"), jfe_weak_rows = paste(jfe_rows[uneven$weak], collapse = "\n"),
  jfe_table = uneven, jfe_more = more, jfe_strength = strength,
  jfe_max = max(uneven$reject), jfe_sargan_max = max(uneven$sargan[!uneven$weak], na.rm = TRUE), jfe_sargan_weak = max(uneven$sargan[uneven$weak])
), "paper/study_stats.rds")
cat(nrow(d), "designs, highest rate", max(d$reject), "\n")
cat(nrow(uneven), "judge designs, highest rate", max(uneven$reject), "against", max(uneven$sargan, na.rm = TRUE), "\n")
print(more[order(-more$reject), ][1:8, ])
print(uneven[c("spread", "reject", "sargan")], row.names = FALSE); print(strength[order(strength$f), ], row.names = FALSE)
