# Build the bundled card1995 dataset.
#
# Source: Card, D. (1995). "Using Geographic Variation in College Proximity
# to Estimate the Return to Schooling." In Aspects of Labour Market
# Behaviour: Essays in Honour of John Vanderkamp, ed. L. N. Christofides,
# E. K. Grant, and R. Swidinsky. Toronto: University of Toronto Press,
# pp. 201-222.
#
# The raw data are from the National Longitudinal Survey of Young Men,
# 1966-1976. We obtain the cleaned extract from the `wooldridge` R
# package (Shea, J. M., `wooldridge: 115 Data Sets from "Introductory
# Econometrics: A Modern Approach"`, CRAN). Versions 1.4-3 and 1.4-7 give
# the same data.
#
# We keep the subset of columns needed for IV-validity illustrations and
# add a binary `college` indicator (educ >= 16) for use with tests that
# require a binary treatment, notably Kitagawa (2015).

library(wooldridge)

raw <- wooldridge::card

card1995 <- data.frame(
  id           = seq_len(nrow(raw)),
  lwage        = raw$lwage,
  educ         = raw$educ,
  college      = as.integer(raw$educ >= 16),
  near_college = as.integer(raw$nearc4),
  age          = raw$age,
  exper        = raw$exper,
  black        = as.integer(raw$black),
  south        = as.integer(raw$south),
  smsa         = as.integer(raw$smsa),
  south66      = as.integer(raw$south66),
  smsa66       = as.integer(raw$smsa66),
  married      = as.integer(raw$married == 1)  # the source has codes 1 to 6
)

# Sanity checks
stopifnot(
  # Sample sizes and treatment shares in Table I of Kitagawa (2015)
  identical(as.integer(table(card1995$near_college)), c(957L, 2053L)),
  identical(round(as.numeric(tapply(card1995$college, card1995$near_college, mean)), 2),
            c(0.22, 0.29)),
  # Marital status is missing for seven men. No other column has gaps.
  sum(is.na(card1995$married)) == 7,
  !anyNA(card1995[names(card1995) != "married"]),
  all(card1995$near_college %in% c(0, 1)),
  all(card1995$college %in% c(0, 1)),
  all(card1995$married %in% c(0, 1, NA))
)

# Save to data/ (use version 2 for R >= 3.5 compatibility per CRAN)
usethis::use_data(card1995, overwrite = TRUE, version = 2, compress = "xz")
