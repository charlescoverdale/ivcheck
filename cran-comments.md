# CRAN submission comments: ivcheck 0.1.4

## Reason for this submission

A correctness release. An audit against the published algorithms and
simulation found that 0.1.3 rejects valid instruments far too often,
mostly when the instrument cells differ in size, and that several other
paths gave wrong results. Results change for `iv_kitagawa()`, `iv_mw()` and
`iv_power()`.

`iv_testjfe()` is removed. In 0.1.3 it rejected valid instruments too often.
It went beyond the published test it was based on, so there was no published
answer to check a corrected version against. No CRAN package uses it.

Two arguments of `iv_mw()` (`basis_order`, `x_grid_size`) and one of
`iv_kitagawa()` (`multiplier`) are deprecated and give a warning.

Details in NEWS.md.

## R CMD check results

0 errors | 0 warnings | 0 notes on macOS (R 4.5.2).

If the check machine cannot reach the time server it adds "unable to verify
current time", which is not about the package.

## Downstream dependencies

None on CRAN.
