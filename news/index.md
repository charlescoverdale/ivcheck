# Changelog

## ivcheck 0.1.4

**Rerun any analysis that used an earlier version.**
[`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
and
[`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
rejected valid instruments far too often, mostly when few observations
had one of the instrument’s values.
[`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
rejected them up to 77% of the time when the outcome varies more for
some judges than for others, about a quarter of the time in one design
where judges differ little, and was wrong with covariates, weights or
`basis_order` above 1. Almost every p-value changes.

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
  cases. Judges and instrument values also keep their names in
  `binding`, `pairwise_late` and `worst_pair`: judge 107 was reported as
  judge 7.

- Arguments that a test does not have, such as `x` in
  [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md),
  now give a warning. They were ignored without one.

- **[`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
  rejected valid instruments when the variance of the outcome differs
  between judges.** It compared its statistic with a chi-squared
  distribution, as the Sargan test does. That is right only if the
  outcome varies equally for every judge. It does not if courts differ
  in how common the outcome is, or if the treatment affects people
  differently. With three large courts where 6% of cases have the
  outcome and two small ones where 40% do, the 5% test rejected a valid
  instrument about half the time. The other way round, it hardly ever
  rejected. The p-value now uses the variance of each judge’s own cases,
  and an approximation of Box (1954) to the distribution. **Results
  change** for every call: little where variances are equal, a lot where
  they are not. A judge’s own variance can be far too small by chance,
  for example if the outcome is rare. So there is a second p-value with
  one variance for all, and the larger is reported. `p_values` has both,
  and there is a warning if only the first is below `alpha`. The new
  field `df` has the degrees of freedom. The bootstrap allows for the
  same differences.

- **[`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
  rejected valid instruments when judges differ little.** Like the
  Sargan test, it took the slope of two-stage least squares, which
  treats the share that each judge treats as known. It is an estimate.
  If treated people would have had other outcomes anyway, the slope is
  then pulled away from the effect, and the judges look too far from the
  line. With 100 judges of 50 cases who treat 40 to 60% of people, the
  5% test rejected a valid instrument about a quarter of the time and
  now rejects 3.4%. The test now works out a p-value for every slope and
  reports the largest, so it rejects only if no slope fits. **Results
  change** for every call: p-values are a little larger where judges
  differ clearly, and clearly larger with three to five judges.
  `test_slope` has the slope of the largest p-value. `coef`, `binding`
  and `worst_pair` still use the old one. In 40 designs built to break
  the test, the highest rejection rate is 5.7%.

- **[`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
  and
  [`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md)
  left the courts out of a fitted model with judges in courts.** Judge
  and court dummies are then collinear. `fixest` drops the courts from
  its first stage, where `ivcheck` looked for the controls, so the test
  ran without them and could reject a valid instrument every time.
  `ivreg` with the judges before the courts drops judges instead, and
  the test put those together as one judge and missed violations. All
  judges and all controls are now used, whatever the order.

- [`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
  warns if judges differ too little for it to find much, and the new
  field `first_stage` has the F statistic behind that. It also warns if
  any judge has fewer than ten cases.

- `statistic` and `df` of
  [`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
  give back the p-value: compare `statistic / df[1]` with an F
  distribution.

- [`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
  stops if `x` contains the treatment, or if every judge treats the same
  share. It gave a p-value made of rounding error.

- The output of
  [`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
  and
  [`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md)
  says that a rejection by the test for judges can also mean that the
  effect of the treatment differs between people. That was only in the
  help page.

- **`iv_power(method = "testjfe")` gave numbers that depended on how the
  judges are numbered.** The direct effect was `delta` times the judge’s
  number. It is now drawn at random for each judge, with a standard
  deviation of `delta` standard deviations of the outcome. **Results
  change.** For the other tests `delta` is now the effect between the
  lowest and the highest value of the instrument, so it no longer
  depends on the coding. That changes nothing for an instrument coded 0
  and 1.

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
  such as a village. It then compares neighbouring groups that have
  nothing in common, and rejected a valid instrument 42% of the time in
  one design.

- A [`feols()`](https://lrberge.github.io/fixest/reference/feols.html)
  model with clustered standard errors gives a message: the tests treat
  rows as independent.

- **[`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
  with covariates that differ between judges, such as court dummies,
  hardly ever rejected.** The outcome and treatment were residualised on
  `x`, but the judge dummies were not, and the degrees of freedom
  ignored the judge contrasts that `x` absorbs. Both are now accounted
  for, as in a Sargan test with `x` as controls. **Results change**
  whenever `x` is used: with 40 judges in 10 courts the degrees of
  freedom go from 38 to at most 30. In that design, with 50 cases per
  judge, the 5% test rejected a valid instrument 0.7% of the time and
  now rejects 4.3%. It found direct effects of 0.4 standard deviations
  of four judges in 41% of samples and now does in 74%.

- **`iv_testjfe(basis_order = 2)` or higher had the wrong size.** The
  residual variance used the slope of the fitted function between 0 and
  1 for every judge. It now uses the slope at each judge’s own
  propensity (the delta method). **Results change** for `basis_order`
  above 1. In 26 designs with sorting on gains and a valid instrument,
  the 5% test rejected up to 9.7% of the time. In 31 designs it now
  rejects at most 3.7%.

- [`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
  leaves out judges whose cases all have zero weight. It stopped with an
  error.

- **Weights in a fitted model are used.**
  [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md),
  [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md),
  [`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
  and
  [`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md)
  ignored the weights of a weighted
  [`feols()`](https://lrberge.github.io/fixest/reference/feols.html) or
  `ivreg()` model without a message. **Results change** for those
  models: in one judge example with 3,000 cases the p-value goes from
  0.0025 to 0.0001, the same as passing the weights by hand. An explicit
  `weights` argument still takes precedence.

- **The tests use the data the model was fitted to.** For
  [`feols()`](https://lrberge.github.io/fixest/reference/feols.html)
  models they read the outcome again from the data frame, so editing it
  after the fit changed the answer. The outcome and treatment now come
  from the fit, and the tests stop if the instrument or the controls no
  longer match it. Models with an offset also stop.

- Judge models can now be tested as they are usually written:
  [`feols()`](https://lrberge.github.io/fixest/reference/feols.html)
  with a factor or `i(judge)` as the instrument, `ivreg()` with a factor
  instrument, factor controls, a logical treatment, and a matrix of
  judge dummies as `z` (which the help page already allowed). All of
  these stopped with an error.

- [`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md)
  gives the real reason a model cannot be tested. It said that a model
  with fixed effects “does not appear to be an IV model”. It also passes
  each test only the arguments that test has, and leaves out
  [`iv_kitagawa()`](https://charlescoverdale.github.io/ivcheck/reference/iv_kitagawa.md)
  and
  [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
  when there are more than 50 judges, instead of stopping.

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

- [`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
  with an outcome that does not vary gave a p-value of 1e-10, from
  rounding error. It now gives 1.

- [`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
  stops if no judge has a second case, for instance when the instrument
  is continuous, because nothing is left to measure chance differences
  with. It gave a missing p-value.

- Judges and instrument values can be text or logical, not only numbers
  and factors.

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

- The help pages of the three tests now say that rows are treated as
  independent, also when the fitted model has clustered standard errors,
  and what to pass instead of a model with fixed effects.

- The help pages, the README and the paper now say that
  [`iv_mw()`](https://charlescoverdale.github.io/ivcheck/reference/iv_mw.md)
  runs Kitagawa’s test when there are no covariates, and that
  [`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
  is part of a test in the online appendix of Frandsen, Lefgren and
  Leslie (2023), not of the main test in the article.

- [`vignette("with-fixest")`](https://charlescoverdale.github.io/ivcheck/articles/with-fixest.md)
  said that `modelsummary` picks up the results of
  [`iv_check()`](https://charlescoverdale.github.io/ivcheck/reference/iv_check.md)
  by itself, and passed it an argument, `gof_custom`, that it does not
  have. The guide now adds the p-value as a row, and runs the code.

- `modelsummary()` cannot read the results of these tests, although the
  entry for 0.1.0 said that it could.
  [`broom::glance()`](https://generics.r-lib.org/reference/glance.html)
  can.

### Other changes to `iv_testjfe()`

- **Bug fix, results change.** With uneven `weights`,
  `iv_testjfe(method = "bootstrap")` could over-reject: 7.6% at the 5%
  level with lognormal survey weights, and 6.7% with weights of 1 or 4
  at 40 cases per judge (binary treatment, 20 judges). A few large
  weights can dominate a judge’s perturbation, and a Rademacher sum of a
  few dominant terms has thinner tails than the normal weighted mean it
  stands in for. The bootstrap now draws Gaussian multipliers when the
  positive weights vary, giving 5.6% and 5.7% in those designs. A
  per-judge degrees-of-freedom rescaling of the perturbation was also
  tested and over-corrected. Without weights, or when every positive
  weight is equal, results are identical.

- **Bug fix, results change.** The default asymptotic
  [`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
  p-value with `weights` treated each judge’s total weight as its sample
  size. A weighted mean of independent residuals has variance
  `sigma^2 * sum(w^2) / sum(w)^2`, so with uneven survey weights the
  statistic was inflated by about `mean(w^2) / mean(w)^2`. With weights
  of 1 or 4 that factor is 1.36, and the 5% test rejected valid
  instruments 24 to 29% of the time (20 judges, 150 cases each). Each
  judge is now weighted by its Kish effective sample size
  `sum(w)^2 / sum(w^2)`, and the residual variance is pooled with
  weights `w^2` and an exact degrees-of-freedom correction. Across
  survey, precision, outcome-correlated, lognormal, zero and small-judge
  weight designs the asymptotic test now rejects 3.0 to 5.7% (lognormal
  survey weights: 89.6% before). The exception is binary treatment with
  very uneven (lognormal) precision weights, where it rises from 4.4% to
  7.8%, because the old total-weight precision is right for precision
  weights. Rows with zero weight now drop out exactly; before, they
  still counted in the degrees of freedom. The bootstrap statistic uses
  the same precision. `weights` now has its own entry on the help page.
  Without weights, or with equal weights, results are identical.

- **Bug fix, results change.**
  [`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
  with `weights` built its multiplier-bootstrap perturbations without
  the weights: each judge’s term summed unweighted deviations and
  divided by the judge’s row count, while the statistic is built from
  weighted judge means. The bootstrap therefore mismeasured the sampling
  noise of those means. With survey weights of 1 or 4 it rejected valid
  instruments 22 to 29% of the time at the 5% level (20 judges, 150
  cases each). With precision weights (error variance proportional to 1
  / weight) it never rejected. Each term is now the multiplier analogue
  of the weighted mean, and `method = "bootstrap"` rejects 3.6 to 5.8%
  in every weighted design, in line with the unweighted case. Rows with
  zero weight no longer enter the bootstrap. Without weights, and for
  the asymptotic p-value, results are identical.

- **Bug fix, results change.**
  [`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
  with a multivalued treatment and covariates `x` built its
  multiplier-bootstrap perturbation from the raw treatment indicators
  but centred them on the judge means of the covariate-residualised
  indicators. The mismatch added an offset of about `P(D = m)` to every
  term and inflated the bootstrap critical value, so
  `method = "bootstrap"` almost never rejected: 0.0 to 0.1% at the 5%
  level in valid designs with 12 judges and 200 cases each, against 2.2%
  without covariates. The bootstrap now uses the residualised
  indicators, giving about 4%. Without covariates, for binary treatment,
  and for the default asymptotic p-value, results are identical.

- **Documentation:
  [`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
  now states what its linear form assumes.** The help page, README,
  vignette and working paper said that under exclusion and monotonicity
  the per-judge mean outcome must be a linear function of the judge
  propensities. Linearity also needs constant complier effects for
  binary `D`. For multivalued `D` it needs compliers on each treatment
  margin to have the same mean gain whichever judges move them; gains
  may differ across margins. Where people sort into treatment on their
  gains, the default test can reject a valid instrument, with
  probability tending to one in large judge samples. The multivalued
  section now gives the derivation (the null is additive in the
  cumulative propensities `P(D >= m | J)`), drops an unverified citation
  to section 4 of Frandsen, Lefgren and Leslie (2023), and notes that
  the test cannot detect judges ordered differently on different
  margins. Results are unchanged.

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

- The
  [`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md)
  help page understated the test’s empirical size at `K = 20`,
  `N = 3000`. It is 3.9 percent with the asymptotic reference and 4.3
  percent with the bootstrap, not 1.5 and 2.5 percent, so the test is
  closer to its nominal 5 percent than the page said.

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
- [`iv_testjfe()`](https://charlescoverdale.github.io/ivcheck/reference/iv_testjfe.md):
  Frandsen, Lefgren, and Leslie (2023) joint test for exclusion and
  monotonicity in judge-fixed-effects designs. Asymptotic chi-squared
  and multiplier-bootstrap p-values. Supports binary and multivalued
  ordered treatment, survey weights, and covariate residualisation.
  Returns the pairwise-Wald-LATE matrix and the worst deviating pair as
  diagnostics.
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
