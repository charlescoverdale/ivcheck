# CRAN submission comments: ivcheck 0.1.4

## Reason for this submission

A correctness fix, submitted soon after 0.1.3 because it changes results.

`iv_kitagawa()` with an ordered multivalued treatment tested
inequalities at interior treatment levels that do not follow from the
LATE assumptions, so it could reject valid instruments (in one valid
design, in every replication). It now tests only the implications in
Sun (2023, Journal of Econometrics, equation 10). Binary treatments, the
unordered path and `iv_mw()` give identical results to 0.1.3. The
documentation is corrected and regression and size tests are added.

Details in NEWS.md.

## R CMD check results

0 errors | 0 warnings | 3 notes (`R CMD check --as-cran --run-donttest`
with the remote incoming checks, R 4.5.2, macOS):

* Possibly invalid URL `https://orcid.org/0009-0005-0405-6153` (status
  403). This is the maintainer's ORCID iD, generated from the `ORCID`
  comment in `Authors@R`; orcid.org refuses automated requests from the
  check machine. The page resolves in a browser.
* Examples with CPU time over 5 s: the `\donttest{}` example for
  `iv_power()` runs a small Monte Carlo power simulation (50 simulations
  of 100 bootstrap draws each), about 12 s of CPU and 6 s elapsed.
* "Skipping checking HTML validation": the check machine's HTML Tidy is
  too old. This is about the machine, not the package.

## Downstream dependencies

None on CRAN.
