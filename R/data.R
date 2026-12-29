#' Card (1995) proximity-to-college extract
#'
#' A data extract from the National Longitudinal Survey of Young Men,
#' as used in Card (1995) to estimate the return to schooling using
#' proximity to a four-year college as an instrument for years of
#' schooling. The extract adds a binary `college` indicator (16+ years
#' of schooling) so the data can be used with IV-validity tests that
#' require a binary treatment.
#'
#' This is the sample of Table I in Kitagawa (2015): 2,053 men who grew up
#' near a four-year college and 957 who did not. The example reproduces its
#' conclusions. The p-value there is 0.00 without covariates. With five
#' (`smsa`, `smsa66`, `black`, `south` and `south66`) it is between 0.71 and
#' 0.91, depending on the trimming constant, from a different way of
#' conditioning on them. Kitagawa calls the outcome log weekly earnings. In
#' the source it is the log of the hourly wage in cents.
#'
#' @format A data frame with 3010 rows and 13 variables:
#' \describe{
#'   \item{id}{Integer row identifier.}
#'   \item{lwage}{Log of the hourly wage in 1976, in cents (outcome in Card's
#'     specification).}
#'   \item{educ}{Years of completed schooling (continuous; Card's
#'     endogenous regressor).}
#'   \item{college}{Integer 0/1 indicator for `educ >= 16`. Use this
#'     when a test requires a binary treatment.}
#'   \item{near_college}{Integer 0/1 indicator for growing up near a
#'     four-year college (Card's instrument).}
#'   \item{age}{Age in 1976.}
#'   \item{exper}{Years of potential labour-market experience (age minus
#'     schooling minus six).}
#'   \item{black}{Integer 0/1 indicator for black respondents.}
#'   \item{south}{Integer 0/1 indicator for residence in the US South in
#'     1976.}
#'   \item{smsa}{Integer 0/1 indicator for residence in a Standard
#'     Metropolitan Statistical Area (SMSA) in 1976.}
#'   \item{south66}{Integer 0/1 indicator for residence in the US South in
#'     1966.}
#'   \item{smsa66}{Integer 0/1 indicator for residence in an SMSA in 1966.}
#'   \item{married}{Integer 0/1 indicator for married respondents (code 1
#'     of the six marital-status codes in the source). `NA` for seven men.}
#' }
#'
#' @source Card, D. (1995). Using Geographic Variation in College
#'   Proximity to Estimate the Return to Schooling. In *Aspects of
#'   Labour Market Behaviour: Essays in Honour of John Vanderkamp*, ed.
#'   L. N. Christofides, E. K. Grant, and R. Swidinsky, 201-222.
#'   University of Toronto Press. Original data from the 1966-1976
#'   National Longitudinal Survey of Young Men. Cleaned extract via
#'   the `wooldridge` package on CRAN.
#'
#' @references
#' Kitagawa, T. (2015). A Test for Instrument Validity. *Econometrica*,
#' 83(5), 2043-2063. \doi{10.3982/ECTA11974}
#'
#' Card, D. (1995). Using Geographic Variation in College Proximity to
#' Estimate the Return to Schooling. In Christofides, Grant, and
#' Swidinsky (eds.), *Aspects of Labour Market Behaviour: Essays in
#' Honour of John Vanderkamp*, 201-222.
#'
#' Shea, J. M. (2026). *wooldridge: 115 Data Sets from "Introductory
#' Econometrics: A Modern Approach, 8e" by Jeffrey M. Wooldridge*. R package
#' version 1.4-7. <https://CRAN.R-project.org/package=wooldridge>
#'
#' @examples
#' data(card1995)
#' summary(card1995$lwage)
#' table(near_college = card1995$near_college,
#'       college      = card1995$college)
#'
#' \donttest{
#' # No covariates: rejected
#' with(card1995, iv_kitagawa(lwage, college, near_college, n_boot = 200,
#'                            parallel = FALSE))
#'
#' # Given the five covariates, through the probability of the instrument
#' p_near <- fitted(glm(near_college ~ smsa + smsa66 + black + south + south66,
#'                      family = binomial, data = card1995))
#' with(card1995, iv_mw(lwage, college, near_college, x = p_near,
#'                      n_boot = 200, parallel = FALSE))
#' }
"card1995"
