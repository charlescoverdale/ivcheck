#' @keywords internal
"_PACKAGE"

# cli's cli_abort(), cli_warn() and cli_inform() call rlang, which cli only suggests
#' @importFrom cli cli_abort cli_inform cli_warn
#' @importFrom rlang abort
#' @importFrom stats quantile sd var rnorm runif ecdf
#' @importFrom parallel mclapply detectCores
NULL
