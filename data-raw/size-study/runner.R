# Runs a table of designs in resumable batches. Each finished design is saved
# at once, so a run can be stopped and restarted. Usage, from any folder:
#   Rscript <script>.R <shard> <number of shards> <minutes>
# Repeat until it prints "done". Results go to SIZE_OUT (default: results/).
run_designs <- function(name, designs, one, reps, seed) {
  a <- as.integer(c(commandArgs(TRUE), NA, NA, NA)[1:3]); a[is.na(a)] <- c(1L, 1L, 9L)[is.na(a)]
  out <- file.path(Sys.getenv("SIZE_OUT", file.path(here, "results")), name)
  dir.create(out, recursive = TRUE, showWarnings = FALSE); t0 <- Sys.time()
  todo <- which((seq_len(nrow(designs)) - 1L) %% a[2] == a[1] - 1L)
  for (i in todo) {
    f <- file.path(out, sprintf("%04d.rds", i)); if (file.exists(f)) next
    if (difftime(Sys.time(), t0, units = "mins") > a[3]) { cat("more to do\n"); quit(status = 3) }
    m <- if (is.null(designs$reps)) reps else designs$reps[i]
    r <- vapply(seq_len(m), function(s) { set.seed(seed + 100000L * i + s); one(designs[i, ]) }, one1(designs[i, ], one, seed))
    saveRDS(list(design = designs[i, ], p = r), f)
  }
  cat("done\n")
}
one1 <- function(d, one, seed) { set.seed(seed); x <- one(d); x[] <- 0; x }
collect <- function(name, dir = Sys.getenv("SIZE_OUT", file.path(here, "results"))) {
  f <- list.files(file.path(dir, name), full.names = TRUE)
  do.call(rbind, lapply(f, function(x) { r <- readRDS(x); p <- r$p; if (is.null(dim(p))) p <- rbind(p = p)
    cbind(r$design[names(r$design) != "reps"], as.data.frame(as.list(round(100 * rowMeans(p < 0.05, na.rm = TRUE), 1))), reps = ncol(p)) }))
}
