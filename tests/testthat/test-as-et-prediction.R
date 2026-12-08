# tests/testthat/test-as-et-prediction.R
#
# as_et_prediction() and as_et_prediction_list(): prediction objects built from
# draws made outside brms. Most tests use an analytic fixture with known
# variance components; the last block fits a small brms model and checks that
# rebuilding its et_predict() output from the draws reproduces it.

# ── Fixture: known components ────────────────────────────────────────────────
#   Var(mu)    = 0.25  -> param_var   (slope draws sd 0.5, x = 1)
#   residual   = 0.16  -> residual_var (sd 0.4)
#   perturbation of the mean, sd 0.3 -> env_var 0.09
.ext_fixture <- function(S = 8000L, n = 4L, seed = 11L) {
  set.seed(seed)
  b     <- rnorm(S, 1, 0.5)
  x     <- rep(1, n)
  mu    <- outer(b, x) + matrix(rep(seq_len(n), each = S), S)
  eps   <- matrix(rnorm(S * n, sd = 0.4), S)
  mu_env <- mu + matrix(rnorm(S * n, sd = 0.3), S)
  list(pp = mu + eps, mu = mu, mu_env = mu_env, n = n, S = S)
}

test_that("components match the fixture and the object has et_predict()'s fields", {
  f    <- .ext_fixture()
  pred <- as_et_prediction(f$pp, f$mu, residual_var = 0.16)

  expect_s3_class(pred, "et_prediction")
  expect_identical(pred$source, "external")
  expect_true(all(c("posterior_predict", "posterior_linpred",
                    "predictive_draws", "credible_intervals",
                    "decomposition", "newdata", "model", "n_draws",
                    "interval_type", "include_env_in_ci") %in% names(pred)))
  expect_false(pred$include_env_in_ci)

  dec <- decompose_uncertainty(pred)
  expect_equal(nrow(dec), f$n)
  expect_equal(dec$param_var, rep(0.25, f$n), tolerance = 0.05)
  expect_equal(dec$residual_var, rep(0.16, f$n))
  expect_true(all(dec$env_var == 0))
  expect_budget_closes(dec, pred)

  # Intervals come from the predictive draws, as in et_predict().
  expect_equal(pred$credible_intervals,
               ErrorTracer:::.compute_ci(f$pp, c(0.5, 0.8, 0.9, 0.95)))
})

test_that("the default residual variance is estimated from the draws", {
  f    <- .ext_fixture()
  pred <- as_et_prediction(f$pp, f$mu)
  expect_equal(pred$decomposition$residual_var, colMeans((f$pp - f$mu)^2))
  expect_equal(pred$decomposition$residual_var, rep(0.16, f$n), tolerance = 0.05)
})

test_that("env_linpred adds the environmental component and widens the draws", {
  f    <- .ext_fixture()
  pred <- as_et_prediction(f$pp, f$mu, env_linpred = f$mu_env,
                           residual_var = 0.16)
  dec  <- pred$decomposition

  expect_true(pred$include_env_in_ci)
  expect_equal(pred$predictive_draws, f$mu_env + (f$pp - f$mu))
  expect_equal(dec$env_var, rep(0.09, f$n), tolerance = 0.25)
  expect_budget_closes(dec, pred)

  # include_env_in_ci = FALSE keeps the env-free draws for the interval but
  # still reports the component.
  pred0 <- as_et_prediction(f$pp, f$mu, env_linpred = f$mu_env,
                            include_env_in_ci = FALSE)
  expect_equal(pred0$predictive_draws, f$pp)
  expect_gt(mean(pred0$decomposition$env_var), 0)
})

test_that("interval_type = 'linpred' builds intervals from the mean draws", {
  f    <- .ext_fixture()
  pred <- as_et_prediction(f$pp, f$mu, interval_type = "linpred",
                           ci_levels = 0.9)
  expect_equal(pred$credible_intervals, ErrorTracer:::.compute_ci(f$mu, 0.9))
})

test_that("downstream methods accept the object", {
  f     <- .ext_fixture(S = 2000L, n = 6L)
  train <- rnorm(30, 3, 1.5)
  pred  <- as_et_prediction(f$pp, f$mu, residual_var = 0.16,
                            newdata = data.frame(year = 2020 + seq_len(f$n)),
                            response_col = "dz", training_response = train)
  obs   <- data.frame(dz = colMeans(f$mu) + rnorm(f$n, sd = 0.4))

  # The response column is inferred from the stand-in model.
  cal <- et_calibrate(pred, obs)
  expect_true(all(c("ci_level", "observed_coverage") %in% colnames(cal)))

  pit <- et_pit(pred, obs)
  expect_equal(nrow(pit), f$n)
  expect_true(all(pit$pit >= 0 & pit$pit <= 1))

  # Climatology null from the stored training response.
  sk <- et_skill_score(pred, obs, time_col = "year")
  expect_equal(nrow(sk), f$n)

  # Default response_scale from the stored training response.
  sl <- suppressMessages(shelf_life(pred, time_col = "year"))
  expect_s3_class(sl, "et_shelf_life")
  expect_equal(unique(sl$plausible_range), diff(range(train)))
  expect_equal(sl$time, 2020 + seq_len(f$n))

  expect_output(print(pred), "external draws")
})

test_that("without a training response the callers must supply the references", {
  f    <- .ext_fixture(S = 500L)
  pred <- as_et_prediction(f$pp, f$mu)
  expect_error(shelf_life(pred), "response_scale")
  expect_error(et_calibrate(pred, data.frame(y = 1:4)), "response_col")
  expect_s3_class(shelf_life(pred, response_scale = c(0, 10)), "et_shelf_life")
})

test_that("bad inputs are refused with a pointer to the problem", {
  f <- .ext_fixture(S = 200L)
  expect_error(as_et_prediction(f$pp, f$mu[, -1]), "matched row for row")
  expect_error(as_et_prediction(f$pp, f$mu, env_linpred = f$mu[-1, ]),
               "env_linpred")
  bad <- f$pp; bad[1, 1] <- NA
  expect_error(as_et_prediction(bad, f$mu), "missing or infinite")
  expect_error(as_et_prediction(f$pp, f$mu, newdata = data.frame(a = 1:3)),
               "match one to one")
  expect_error(as_et_prediction(f$pp, f$mu, residual_var = c(1, 2)),
               "residual_var")
  expect_error(as_et_prediction(f$pp, f$mu, residual_var = -1), "residual_var")
  expect_error(as_et_prediction(f$pp, f$mu, training_response = 1:5),
               "needs response_col")
  expect_error(as_et_prediction(f$pp, f$mu, ci_levels = 1.2), "ci_levels")
  expect_error(as_et_prediction(f$pp[1, , drop = FALSE], f$mu[1, , drop = FALSE]),
               "at least two draws")
})

test_that("a vector of draws is one observation", {
  set.seed(4)
  mu <- rnorm(300)
  pred <- as_et_prediction(mu + rnorm(300, sd = 0.1), mu)
  expect_equal(ncol(pred$predictive_draws), 1L)
  expect_equal(nrow(pred$credible_intervals), 4L)
})

test_that("et_sobol() refuses a prediction that carries no fit", {
  f    <- .ext_fixture(S = 200L)
  pred <- as_et_prediction(f$pp, f$mu)
  expect_error(et_sobol(pred), "carries draws only")
})

# ── Grouping ─────────────────────────────────────────────────────────────────

.ext_unit <- function(slope, years = 2023:2025, S = 1000L) {
  mu <- outer(rnorm(S, slope, 0.05), seq_along(years))
  as_et_prediction(mu + matrix(rnorm(S * length(years), sd = 0.2), S), mu,
                   residual_var = 0.04,
                   newdata = data.frame(year = years),
                   response_col = "y")
}

test_that("as_et_prediction_list adds the grouping column and stacks newdata", {
  set.seed(5)
  pl <- as_et_prediction_list(list(a = .ext_unit(0.1), b = .ext_unit(-0.2)),
                              grouping = "locus")
  expect_s3_class(pl, "et_prediction_list")
  expect_identical(pl$grouping, "locus")
  expect_equal(pl$newdata$locus, rep(c("a", "b"), each = 3))
  expect_equal(pl$predictions$a$newdata$locus, rep("a", 3))

  obs <- data.frame(locus = rep(c("a", "b"), each = 3), year = rep(2023:2025, 2),
                    y = c(0.1, 0.2, 0.3, -0.2, -0.4, -0.6))
  cal <- et_calibrate(pl, obs)
  expect_setequal(unique(cal$group), c("a", "b"))
  pit <- et_pit(pl, obs)
  expect_equal(nrow(pit), 6L)
  sl <- shelf_life(pl, response_scale = c(-1, 1), time_col = "year")
  expect_setequal(names(attr(sl, "horizon_by_group")), c("a", "b"))
  expect_equal(nrow(decompose_uncertainty(pl)), 6L)
})

test_that("as_et_prediction_list keeps NULL groups and checks its input", {
  set.seed(6)
  pl <- as_et_prediction_list(list(a = .ext_unit(0.1), b = NULL))
  expect_null(pl$predictions$b)
  expect_equal(nrow(pl$newdata), 3L)

  expect_error(as_et_prediction_list(list(.ext_unit(0.1))), "named")
  expect_error(as_et_prediction_list(list(a = .ext_unit(0.1), a = .ext_unit(0.2))),
               "unique")
  expect_error(as_et_prediction_list(.ext_unit(0.1)), "list of et_prediction")
  expect_error(as_et_prediction_list(list(a = 1)), "not an et_prediction")

  wrong <- .ext_unit(0.1)
  wrong$newdata$group <- "z"
  expect_error(as_et_prediction_list(list(a = wrong)), "differ from its name")

  other <- .ext_unit(0.1)
  other$newdata$extra <- 1
  expect_error(as_et_prediction_list(list(a = .ext_unit(0.1), b = other)),
               "different columns")
})

# ── Round trip through a brms fit ────────────────────────────────────────────
# Rebuilding an et_predict() result from its own draws must reproduce it: the
# constructor and et_predict() share every helper after the draws are made.

skip_if_not_installed("brms")
skip_on_cran()

test_that("as_et_prediction reproduces et_predict() from the same draws", {
  set.seed(21)
  d   <- data.frame(x = rnorm(40))
  d$y <- 0.6 * d$x + rnorm(40, sd = 0.5)
  fit <- suppressWarnings(et_fit(y ~ x, data = d, chains = 2, iter = 1000,
                                 warmup = 500, cores = 1, refresh = 0,
                                 seed = 21))
  nd  <- data.frame(x = c(-1, 0, 1.5), t = 1:3)
  ref <- et_predict(fit, newdata = nd, env_noise = list(x = 0.3), seed = 3)

  ext <- as_et_prediction(ref$posterior_predict, ref$posterior_linpred,
                          env_linpred  = ref$lp_perturbed,
                          residual_var = mean(ref$sigma_draws^2),
                          newdata      = nd,
                          response_col = "y", training_response = d$y)

  expect_equal(ext$predictive_draws, unname(ref$predictive_draws))
  expect_equal(ext$credible_intervals, ref$credible_intervals)
  expect_equal(ext$decomposition, ref$decomposition)

  obs <- data.frame(y = 0.6 * nd$x + rnorm(3, sd = 0.5))
  expect_equal(et_calibrate(ext, obs), et_calibrate(ref, obs))
  expect_equal(et_pit(ext, obs, randomize = FALSE),
               et_pit(ref, obs, randomize = FALSE))
  expect_equal(et_skill_score(ext, obs, time_col = "t"),
               et_skill_score(ref, obs, time_col = "t"))
  expect_equal(shelf_life(ext, response_scale = c(-2, 2), time_col = "t"),
               shelf_life(ref, response_scale = c(-2, 2), time_col = "t"))
})
