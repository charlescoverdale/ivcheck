# Bootstrap helpers shared by the tests. Not exported.

n_cores <- function() {
  if (nzchar(Sys.getenv("_R_CHECK_LIMIT_CORES_", ""))) return(2L)
  cores <- parallel::detectCores()
  if (is.na(cores)) 1L else min(4L, max(1L, cores - 1L))
}

# lapply(x, fn), across cores on POSIX systems if `parallel`. Forked workers
# start from their own random state, so a call to set.seed() would not carry
# over to them. The seeds are therefore drawn here, in the main process.
par_lapply <- function(x, fn, parallel) {
  if (!isTRUE(parallel) || .Platform$OS.type != "unix") return(lapply(x, fn))
  seeds <- sample.int(.Machine$integer.max, length(x))
  out <- parallel::mclapply(seq_along(x), function(i) {
    set.seed(seeds[i])
    fn(x[[i]])
  }, mc.cores = n_cores())
  failed <- vapply(out, inherits, logical(1), what = "try-error")
  if (any(failed)) {
    cli::cli_abort("A parallel worker failed: {conditionMessage(attr(out[[which(failed)[1L]]], 'condition'))}")
  }
  out
}

# n_boot draws of a scalar statistic.
par_boot <- function(n_boot, one_boot, parallel) {
  unlist(par_lapply(seq_len(n_boot), function(b) one_boot(),
                    parallel && n_boot >= 100L), use.names = FALSE) %||% numeric(0)
}
