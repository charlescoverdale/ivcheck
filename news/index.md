# Changelog

## ivcheck 0.1.4

**Rerun any analysis that used an earlier version.**
[`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
and
[`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
rejected valid instruments far too often, mostly when few observations
had one of the instrument’s values. Almost every p-value changes.

### Removed: `iv_testjfe()`

The test for judge designs is gone, and so are
`iv_power(method = "testjfe")` and `vignette("judge-designs")`. It was
based on Frandsen, Lefgren and Leslie (2023) but went beyond their test,
so there was no published answer to check it against.

| Removed | Use instead |
|----|----|
| `iv_testjfe()` | The Stata module `testjfe` by Frandsen, one of the authors: `ssc install testjfe` |

### If you used `iv_testjfe()`

Don’t rely on a rejection. These faults are in version 0.1.3:

- It rejected valid instruments if the outcome varies more for some
  judges than for others: 82% of the time at the 5% level in 1,000
  simulated samples, with nine judges of 200 cases and 16 of 20 cases
  whose outcomes vary twice as much.
- It rejected valid instruments if judges treat similar shares of
  people: 27% of the time with 100 judges of 50 cases who treat 40 to
  60%, when treated people would have had other outcomes anyway.
- It was wrong with covariates, with weights and with `basis_order`
  above 1.

### Corrections from the last check

- **A fitted `fixest` model could be rejected because of rounding.** The
  outcome was read as fitted value plus residual, which is not exactly
  the outcome, and the error differs between the instrument’s values.
  With an outcome such as a change of -3 to 3, the test rejected a valid
  instrument in 65% of samples; from the same data as vectors, in none.
  Outcomes with many distinct values, such as wages, were not affected.
  Version 0.1.3 does not have this fault.

- The same rounding made about half the models with a covariate and a
  clear first stage stop with “`d` must be a binary 0/1 vector” in one
  simulation. Version 0.1.3 has it too.

- If the outcome or the treatment in the data frame has changed since
  the model was fitted, the tests stop. Before, only a change in the
  instrument or a covariate did that.

- A treatment given as text with more than two values stops with an
  error. It was put in alphabetical order, so “full” came before “none”.

- [`iv_power()`](https://charlescoverdale.github.io/ivcheck/reference/iv_power.md)
  stops if it is given a covariate `x`. It simulated an outcome that did
  not depend on `x`, and so gave the power of other data.

- There is a warning if `n_boot` is too small for `alpha`, and the
  verdict no longer prints a level of 0.001 as 0.00.

- The help says that very uneven survey weights that depend on the
  outcome can make the test reject a valid instrument 11 to 14% of the
  time in cells of 60 to 300 rows.

- The paper credits the inequalities to Balke and Pearl (1997) and
  Heckman and Vytlacil (2005), whose work Kitagawa (2015) builds on.

### Bug fixes

These came from an audit of every exported function against independent
calculations, published algorithms and simulation. Each fix has a test
that failed before it.

- **[`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
  rejected valid instruments far too often when the instrument cells
  differ in size.** The bootstrap perturbed each cell round its own mean
  and reused the observed standard errors. In a small cell with few or
  no cases in an interval both collapse to about zero, so chance gaps
  looked significant. The default is now the bootstrap Kitagawa

  2015. gives (Algorithms 2.1 and 3.1): both cells are redrawn from the
        pooled sample and the whole statistic is recomputed. **Results
        change:** p-values rise, most where one cell is small. With 10%
        of 600 observations at `Z = 1`, a random instrument and a
        continuous outcome, the 5% test rejected 38% of the time and now
        rejects 0.2%. Over 135 designs with a valid instrument (5 to 50%
        of the sample at `Z = 1`, 300 to 2,000 observations, continuous,
        discrete and tied outcomes, with no, a weak and a strong first
        stage) the highest rejection rate was 77% and is now 5.8%. With
        three or five instrument values, three treatment values or
        uneven survey weights (41 designs) it was 48%. It is now 5.7%,
        apart from one design with 7.7% in 300 samples and 4.7% in
        1,000.
        [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
        without `x` changes in the same way.

- **A weak first stage could make a valid instrument look invalid.** The
  direction of the first stage is estimated. If the estimate has the
  wrong sign, the compliers look like a violation. With 5% compliers and
  two cells of 300,
  [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
  rejected 14% of the time at the 5% level. Each pair of cells is now
  tested in both directions and the larger p-value is reported. A clear
  first stage gives the same result as before. The new field `reversed`
  says whether the other direction was used.

- The `multiplier` argument of
  [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
  is deprecated. The default, `NULL`, is the pooled bootstrap. Naming a
  multiplier still runs the old bootstrap, with a warning. The new field
  `bootstrap` says which was used.

- **[`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
  with `x` has a new statistic and new critical values. Results change
  for every call.** The old version had four faults:

  - It tested only events of the form `Y <= y`, so it missed violations
    in the upper part of the outcome distribution and the answer
    depended on the sign of the outcome. On Card’s data with `x = age`
    the p-value was 0.71 for `lwage` and 0.00 for `-lwage`.
  - It rejected valid instruments far too often: up to 90% of the time
    in simulations at the 5% level. It had the same bootstrap fault as
    [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md),
    and multiplied the statistic by `sqrt(n)` twice, which made the
    moment selection drop inequalities close to binding.
  - It compared cubic curves in `x`. If the outcome and the instrument
    depend on `x` in some other way, the curves differ between
    instrument cells even when the instrument is valid.
  - It depended on the units of `x`. Covariates such as a year or an
    income stopped with a message about too few distinct values.

  The test now compares rows that have similar `x` and different values
  of the instrument, over intervals of the outcome and ranges of `x`.
  Critical values come from shuffling the instrument among those rows.
  It assumes no shape for anything in `x`. It is not the procedure of
  the paper: the help page and the source say how it differs and why it
  is valid. In 137 designs with a valid instrument, some built to break
  it, it rejected at most 4.6% of the time at the 5% level. Card’s
  instrument given age alone is now rejected (p = 0.01). The README and
  the vignette, which read the old result as support for the instrument,
  are rewritten.

- `basis_order` and `x_grid_size` of
  [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
  are no longer used, and give a warning. The fields `basis_order`,
  `basis_order_auto`, `basis_order_cv` and `post_selection_valid` are
  gone from its result. With `x`, `binding` has the range of `x` as
  `x_lower` and `x_upper`.

- The advice for several covariates was to reduce them to an index that
  predicts the treatment. That does not work. With a binary instrument,
  use the fitted probability of the instrument given the covariates: see
  “Several covariates” in
  [`?iv_mw`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md).
  The README also suggested subtracting group means from the outcome and
  the treatment for models with fixed effects, which the tests cannot
  use. That advice is gone.

- `iv_kitagawa(weighting = "unweighted")` reports the statistic in
  Kitagawa’s equation 2.2. **Results change:** it was `sqrt(n)` too
  large (6.39 instead of 0.32 with 400 observations). The p-value did
  not depend on this.

- With `weights`,
  [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
  divides by the standard error of a weighted share, which allows for
  uneven weights, instead of treating the total weight as the sample
  size. **Results change:** with weights of 1 and 4 on 600 observations,
  one statistic goes from 3.55 to 3.07. The bootstrap redraws rows in
  proportion to their weight, and keeps how uneven the weights are in
  each instrument cell.

- Rows with zero weight no longer count in the sample size of
  [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md).
  **Results change:** 300 observations plus 100 rows of weight zero gave
  a statistic 1.15 times too large.

- The help page of
  [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
  said that a grid of 50 outcome quantiles gives the same supremum as
  every sample point. It gives a value that is smaller or equal. The
  page now says so.

- [`set.seed()`](https://rdrr.io/r/base/Random.html) now reproduces
  p-values with `parallel = TRUE`, the default, in every test and in
  [`iv_power()`](https://charlescoverdale.github.io/ivcheck/reference/iv_power.md).

- **Factor levels are matched by name.** Factors were replaced by the
  position of their levels, but `monotonicity_set` was still compared
  with the original values. An unused level, or `factor(z)` with values
  0, 1 and 2, made `iv_kitagawa(treatment_order = "unordered")` test a
  different restriction without a message. **Results change** in those
  cases. Instrument values also keep their names in `binding`.

- Arguments that a test does not have, such as `x` in
  [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md),
  now give a warning. They were ignored without one.

- `delta` in
  [`iv_power()`](https://charlescoverdale.github.io/ivcheck/reference/iv_power.md)
  is now the effect between the lowest and the highest value of the
  instrument, so it no longer depends on how the instrument is coded.
  That changes nothing for an instrument coded 0 and 1.

- [`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md)
  no longer runs
  [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
  on a model without covariates. That is Kitagawa’s test, and the table
  had it twice. The label of
  [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
  is now “Kitagawa (2015)” without a covariate and “Mourifie-Wan (2017)
  inequalities” with one, because it does not follow their procedure.

- [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
  warns when `x` looks like the number of a group with two to four rows,
  such as a village, or like something measured once for each of them,
  such as the village’s income. It then compares neighbouring groups
  that have nothing in common, and rejected a valid instrument 42% of
  the time in one design.

- A [`feols()`](https://lrberge.github.io/fixest/reference/feols.html)
  model with clustered standard errors gives a message: the tests treat
  rows as independent.

- **Weights in a fitted model are used.**
  [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md),
  [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
  and
  [`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md)
  ignored the weights of a weighted
  [`feols()`](https://lrberge.github.io/fixest/reference/feols.html) or
  `ivreg()` model without a message. **Results change** for those
  models. An explicit `weights` argument still takes precedence.

- **The tests use the data the model was fitted to.** For
  [`feols()`](https://lrberge.github.io/fixest/reference/feols.html)
  models they read the outcome again from the data frame, so editing it
  after the fit changed the answer. The outcome and treatment now come
  from the fit, and the tests stop if the instrument or the controls no
  longer match it. Models with an offset also stop.

- Models with a factor or
  [`i()`](https://lrberge.github.io/fixest/reference/i.html) as the
  instrument, factor controls or a logical treatment can now be tested,
  and so can a matrix of dummies as `z` in
  [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md).
  All of these stopped with an error.

- [`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md)
  gives the real reason a model cannot be tested. It said that a model
  with fixed effects “does not appear to be an IV model”. It also passes
  each test only the arguments that test has. It says so if the
  instrument has 20 values or more, because the tests then find little,
  and it stops with advice if there are more than 50.

- [`iv_power()`](https://charlescoverdale.github.io/ivcheck/reference/iv_power.md)
  keeps the observed number of cases at each instrument value. It drew
  the instrument afresh with equal shares. **Results change** when the
  cells are uneven: with 10% of 1,000 cases at `Z = 1`, power in one
  design was given as 0.98. Simulating the observed split gave 0.52 with
  the old bootstrap, and
  [`iv_power()`](https://charlescoverdale.github.io/ivcheck/reference/iv_power.md)
  now gives 0.34 with the new one.

- `card1995$married` is the 0/1 indicator that its help page describes.
  It held the six marital-status codes of the source. **Results change**
  for anything that uses it: with `educ` and `exper` as controls, its
  coefficient in a regression of `lwage` goes from -0.038 to 0.162.

- `card1995` holds all 3,010 men in the published sample. It left out
  seven whose marital status is missing. It also has `south66` and
  `smsa66`. The package now reproduces the conclusions of Table I in
  Kitagawa (2015): the instrument is rejected without covariates, and is
  not rejected given the paper’s five. **Results change** slightly for
  anything that uses the data.

- Instrument values can be text or logical, not only numbers and
  factors.

- Infinite values, and settings that make no sense (a negative `n_boot`,
  `alpha = 5`, `se_floor = 0`), now stop with a message that says so.

- [`summary()`](https://rdrr.io/r/base/summary.html) shows where the
  largest violation lies with names and rounded numbers. It was a list
  of nine bare numbers for
  [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
  with `x`.

- `rlang` is now installed with the package. On a computer without it,
  every error message was replaced by “there is no package called
  ‘rlang’”.

### Documentation

- The README is shorter and starts from the question a reader has: is my
  instrument valid, and can the data tell me? What matters for one
  function only is on that function’s help page.

- The help pages of the tests now say that rows are treated as
  independent, also when the fitted model has clustered standard errors,
  and what to pass instead of a model with fixed effects.

- The help pages, the README and the paper now say that
  [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
  runs Kitagawa’s test when there are no covariates.

- [`vignette("with-fixest")`](https://charlescoverdale.github.io/ivcheck/articles/with-fixest.md)
  said that `modelsummary` picks up the results of
  [`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md)
  by itself, and passed it an argument, `gof_custom`, that it does not
  have. The guide now adds the p-value as a row, and runs the code.

- `modelsummary()` cannot read the results of these tests, although the
  entry for 0.1.0 said that it could.
  [`broom::glance()`](https://generics.r-lib.org/reference/glance.html)
  can.

### Ordered multivalued treatments

- **Bug fix, results change for multivalued treatments.**
  [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
  with an ordered multivalued treatment (the default
  `treatment_order = "ordered"` whenever `D` takes three or more values,
  and so also
  [`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md)
  on such a model) could reject a valid instrument. Besides the
  inequalities of Sun (2023, Lemma 2.1 and equation 10), it tested the
  cumulative-tail events `D >= l` and `D <= l` jointly with the outcome
  at every interior level `l`. Those inequalities do not follow from the
  LATE assumptions: the instrument can move a complier between two
  values inside such an event (from `D = 1` to `D = 2` inside `D >= 1`,
  say) and change its outcome without breaking exclusion, independence
  or monotonicity. In a valid design where the instrument moves half the
  sample from `D = 1` to `D = 2`, 0.1.3 rejected in every one of 100
  replications at the 5% level (n = 2000); 0.1.4 rejects in 1%. The
  outcome inequalities are now tested only at the lowest and highest
  treatment levels, alongside the existing stochastic dominance check on
  the marginal distribution of `D`, as in Sun (2023). The documentation,
  which claimed the interior events were valid implications, is
  corrected. Reported by Martin Eckhoff Andresen.

- The README and the paper said that these tests were only available as
  Stata or Matlab code, which is wrong. Carr and Kitagawa have an R
  package for Kitagawa’s test on GitHub. Both now name it.

- For ordered multivalued `D`, the `binding` element now names a
  treatment level (`"D = 2"`) rather than a cumulative event
  (`"D >= 1"`).

- New regression and size tests for ordered multivalued `D`, including
  the design above.

## ivcheck 0.1.3

CRAN release: 2026-12-12

- [`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md)
  on a binary-treatment IV model with more than one exogenous control
  stopped with “Could not detect an applicable IV-validity test … The
  model does not appear to be an IV model, or the treatment is not
  binary”, which was wrong on both counts. The model is a supported IV
  fit; its tests were skipped because Kitagawa is unconditional and the
  conditional Mourifie-Wan path takes one control. The error now says
  so, names the number of controls, and gives the workaround. A model
  that is not an IV fit, or whose treatment is not binary, gets its own
  reason rather than a guess between the two.

- Printed p-values from the bootstrap tests no longer show `p = 0` when
  no replication reaches the observed statistic. A bootstrap p-value is
  the share of replications at or above the statistic, so zero only
  bounds it below `1 / n_boot`; it now prints as, for example,
  `p < 0.001`. The stored `p_value` is unchanged.

- Messages and help text no longer cite the package version they were
  written for (“not yet supported in v0.1.2”, “v0.1.0 supports …”,
  “expected for the v0.1.0 stub”). Each said the limit belonged to an
  older release when it still applies to this one.

- [`print.iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/print.iv_check.md)
  and
  [`print.iv_test()`](https://charlescoverdale.github.io/ivcheck/reference/print.iv_test.md)
  showed each statistic and p-value as a quoted string
  (`stat = "5.25", p = "0"`), because they were formatted to text and
  then styled as values. They print as plain numbers again.

- The `iv_testjfe()` help page understated the test’s empirical size at
  `K = 20`, `N = 3000`. It is 3.9 percent with the asymptotic reference
  and 4.3 percent with the bootstrap, not 1.5 and 2.5 percent, so the
  test is closer to its nominal 5 percent than the page said.

## ivcheck 0.1.2

CRAN release: 2026-05-30

### Bug fix (behaviour change)

- [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
  dispatched on a fitted `fixest` or `ivreg` model with exogenous
  controls used to silently drop the controls and return the
  unconditional test. This was wrong when validity is only conditional
  on X. The fitted-model methods now error and direct the user to
  [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
  for the conditional Mourifie-Wan (2017) test, or to the raw-vector
  default method to force an unconditional test on the same data.
- [`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md)
  now filters its applicable-tests list by the presence and
  dimensionality of exogenous controls. Kitagawa is dropped when any
  control is present; Mourifie-Wan is dropped when more than one control
  is present (multivariate X is planned for v0.2.0 via a tensor-product
  series basis). When a test is dropped,
  [`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md)
  emits an informational message explaining why.
- [`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md)
  no longer falls back to running Mourifie-Wan unconditionally when
  handed a model with multivariate controls. That downgrade was the same
  silent-drop bug as the Kitagawa one.

### Documentation

- [`vignette("with-fixest")`](https://charlescoverdale.github.io/ivcheck/articles/with-fixest.md)
  rewritten to demonstrate the new behaviour: the unconditional case,
  the single-control conditional path through
  [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md),
  and the multivariate workaround (propensity-index dimension
  reduction).

## ivcheck 0.1.1

CRAN release: 2026-04-22

CRAN resubmission addressing reviewer feedback (Benjamin Altmann,
2026-04-21):

- [`iv_power()`](https://charlescoverdale.github.io/ivcheck/reference/iv_power.md)
  example: replaced `\dontrun{}` with `\donttest{}` so the example is
  executed by default on CRAN checks (it exceeds the 5-second limit for
  inline examples due to 50 simulations x 100 bootstrap iterations).
- `judge-designs` vignette: save and restore
  [`par()`](https://rdrr.io/r/graphics/par.html) around the two-panel
  diagnostic plot so user `par` settings are not permanently altered.

## ivcheck 0.1.0

First CRAN submission. Three falsification tests for the identifying
assumptions of instrumental variable estimation of the local average
treatment effect, plus a one-shot wrapper.

For known deviations from the published tests (richer family of
ordered-multivalued inequalities than Sun 2023 Lemma 2.1; linearity-test
form of Frandsen, Lefgren, and Leslie 2023; empirical `se_floor = 0.15`
versus Kitagawa 2015’s 0.05-0.10 recommendation), see the “Notes on
fidelity” sub-section of the README and the companion R Journal paper at
`paper/rj/paper.Rmd`.

### New functions

- [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md):
  Kitagawa (2015) variance-weighted Kolmogorov-Smirnov test of
  instrument validity under binary (or ordered multivalued, per
  Sun 2023) treatment and discrete instrument. Supports survey weights,
  user-tunable `se_floor` trimming, and both the unweighted and
  variance-weighted forms. Returns the binding `(z, z', d, y)` interval
  so users can see which outcome region carries the violation.
- [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md):
  Mourifie and Wan (2017) conditional moment-inequality reformulation.
  Without covariates, reduces exactly to the variance- weighted Kitagawa
  test (unit-tested). With a covariate, uses the full
  Chernozhukov-Lee-Rosen (2013) intersection-bounds inference with
  series-regression conditional CDF estimation, heteroscedasticity-
  robust plug-in standard errors, and Andrews-Soares (2010) adaptive
  moment selection.
- `iv_testjfe()`: Frandsen, Lefgren, and Leslie (2023) joint test for
  exclusion and monotonicity in judge-fixed-effects designs. Asymptotic
  chi-squared and multiplier-bootstrap p-values. Supports binary and
  multivalued ordered treatment, survey weights, and covariate
  residualisation. Returns the pairwise-Wald-LATE matrix and the worst
  deviating pair as diagnostics.
- [`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md):
  one-shot wrapper that runs all applicable tests on a fitted IV model
  and returns a tidy summary with overall verdict.
- [`iv_power()`](https://charlescoverdale.github.io/ivcheck/reference/iv_power.md):
  Monte Carlo power simulator anchored to the observed first-stage
  propensities, for sample-size planning and benchmarking.

### S3 methods

- Dispatch on
  [`fixest::feols`](https://lrberge.github.io/fixest/reference/feols.html)
  and
  [`ivreg::ivreg`](https://zeileis.github.io/ivreg/reference/ivreg.html)
  fitted IV models.
- [`print()`](https://rdrr.io/r/base/print.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html),
  [`summary()`](https://rdrr.io/r/base/summary.html) methods for
  `iv_test` and `iv_check`.
- [`broom::glance()`](https://generics.r-lib.org/reference/glance.html)
  methods, registered on load.

### Bundled data

- `card1995`: cleaned 3,003-row extract of the Card (1995) National
  Longitudinal Survey of Young Men data, distributed via the
  `wooldridge` CRAN package. Includes a binary `college` indicator
  (`educ >= 16`) suitable for binary-treatment tests.

### Documentation

- Three vignettes: `getting-started`, `judge-designs`, `with-fixest`.
- A companion R Journal paper in `paper/rj/paper.Rmd`.
- A replication script in `paper/replicate.R` reproducing every
  numerical claim in the paper.

### Scope (v0.1.0 does not cover)

- Continuous instruments (discretise into bins).
- Fuzzy regression discontinuity (planned v0.2.0).
- Fixed-effects IV models: pre-demean within each FE cell and pass
  vectors to the default method.
- Multivariate conditioning in `iv_mw`: supports a single covariate;
  multivariate planned v0.2.0.
- Sun (2023) unordered multivalued D: ordered extension is implemented.
