## Summary

This release (1.4.4) corrects several results that were wrong without a
message, and adds two functions. The version on CRAN is 1.4.3.

**Please note that this release changes numbers, and one default.** The
corrections below affect models with group effects, smooths, offsets or
errors-in-variables terms under driver uncertainty; autocorrelated models whose
times have gaps or that use `cov = TRUE`; and pooled shelf lives. Results
for these cases from earlier versions should be recomputed. `et_fit()` now
fills gaps in the time variable of an `ar()` term by default;
`time_gaps = "ignore"` restores the old behavior. Models with plain predictors
and evenly spaced times give the same predictions as before.

## Corrections

* **Driver uncertainty dropped terms from the forecast.** With `env_noise` or
  `env_ensemble`, `et_predict()` rebuilt the mean from the plain coefficients
  and left out group effects, smooths, offsets and errors-in-variables
  predictors. `brms` now computes the mean, and only the change caused by the
  drivers is added. `et_sobol()` had the same defect.
* **`ar()` terms counted rows, not time.** A gap of several steps counted as
  one, in the fit and in the forecast. Skipped steps are now added as missing
  responses.
* **Forecasts with `cov = TRUE` or `cosy()` ignored the last observations.**
  They are now conditional on the training residuals. For count and proportion
  models, the draws made under driver uncertainty also stay within the support
  of the response; 1.4.3 warned that they might not.
* **`et_shelf_life_pool()` counted forecast rows, not time.** It now measures
  leads from the last training observation, or from the new argument
  `origin_time`.
* **The `"random_walk"` null of `et_skill_score()` ignored the time between
  rows**, even when `time_col` was given.
* **`et_sobol()` ignored `env_cov` and `env_dist`**, and reported the variances
  of a binomial model on the wrong scale.
* **A modeled dispersion parameter**, as in `bf(y ~ x, sigma ~ z)`, gave `NA`
  in the variance budget.

Some calls that returned a wrong number now stop with an explanation, for
example `et_shelf_life_pool()` with unevenly spaced forecasts whose origin is
unknown.

## New features

* `as_et_prediction()` and `as_et_prediction_list()` build a prediction from
  posterior draws made outside `brms`.
* `et_fit()` accepts its formula as text or as a plain `brms::bf()`.

`NEWS.md` gives the details of every change.

## Test environments

* local Linux install (Ubuntu 24.04), R 4.6.2

## R CMD check results

`R CMD check --as-cran` on the built tarball, R 4.6.2 on Linux, with the
`\donttest{}` examples, the vignettes and the PDF manual:

0 errors | 0 warnings | 1 note

**Note, submission cadence.** The incoming check reports "Number of updates in
past 6 months: 7." This release corrects results that were wrong without a
message, which is why it follows 1.4.3 closely. If it is too soon I am happy to
wait and resubmit.

**Slow examples.** Six examples each fit one Bayesian model and are wrapped in
`\donttest{}`. They are already minimal, and nearly all of their time is Stan
model compilation. Together they take about 8 minutes on a machine with other
jobs running.

The `testthat` suite is gated with `skip_on_cran()` and runs in about half a
minute under CRAN's settings. With `NOT_CRAN=true`, all 284 tests (1078
expectations) pass, with none skipped. Vignettes do not fit models at build
time.

## Possibly misspelled words

Earlier incoming checks flagged `Sobol` and `Kaplan` in the Description; the
local check of this version does not. Both are surnames and both are spelled correctly:

* **Sobol** — Ilya M. Sobol', after whom Sobol indices (variance-based global
  sensitivity indices) are named; the package implements them in
  `et_sobol()`.
* **Kaplan** — Edward L. Kaplan, of the Kaplan-Meier estimator, which
  `et_shelf_life_pool()` uses to pool right-censored shelf lives across
  rolling forecast origins.

Neither is a package or software name, so neither is quoted.

## Reverse dependencies

None on CRAN.
