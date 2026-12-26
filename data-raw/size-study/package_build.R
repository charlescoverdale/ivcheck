# Loads ivcheck: the installed copy in IVCHECK_LIB if that is set (to run an
# older version), otherwise the source tree these scripts live in. Results of
# an installed copy are saved under a name ending in "_old".
if (nzchar(Sys.getenv("IVCHECK_LIB"))) {
  library(ivcheck, lib.loc = Sys.getenv("IVCHECK_LIB")); build <- "_old"
} else {
  suppressMessages(pkgload::load_all(file.path(here, "..", ".."), quiet = TRUE)); build <- ""
}
