# CRAN submission comments: ivcheck 0.1.3

## Reason for this submission

Minor fixes gathered since 0.1.2:

* `print.iv_check()` and `print.iv_test()` showed statistics and
  p-values as quoted strings; they print as numbers again.
* The `iv_testjfe()` help page gave the wrong empirical size for the
  test (1.5 and 2.5 percent rather than 3.9 and 4.3 percent).
* `iv_check()` on an IV model with two or more controls stopped with an
  error saying the model was not an IV model or had a non-binary
  treatment. It now says the tests were skipped because of the controls.
* A bootstrap p-value of zero printed as `p = 0`; it now prints as a
  bound such as `p < 0.001`. Stored values are unchanged.
* Messages and help text no longer cite older package versions.

Details in NEWS.md.

## R CMD check results

0 errors | 0 warnings | 1 note (`R CMD check --as-cran --run-donttest`
with the remote incoming checks, R 4.5.2, macOS):

* Examples with CPU time over 5 s: the `\donttest{}` example for
  `iv_power()` runs a small Monte Carlo power simulation (50 simulations
  of 100 bootstrap draws each), about 15 s of CPU (13 s user, 2 s
  system).

The check machine also printed a note about itself rather than the
package: "Skipping checking HTML validation" (its HTML Tidy is too old).

## Downstream dependencies

None on CRAN.
