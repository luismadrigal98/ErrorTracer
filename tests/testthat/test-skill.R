# tests/testthat/test-skill.R
#
# Unit tests for the null-model skill (T6): CRPS helpers, et_skill_score(), and
# the shelf_life() skill gate + default response_scale. No Stan fit needed.

# ── CRPS helpers ─────────────────────────────────────────────────────────────

test_that(".crps_norm matches the closed form for N(0,1) at y=0", {
  # CRPS(N(0,1), 0) = 2*dnorm(0) - 1/sqrt(pi)
  expect_equal(ErrorTracer:::.crps_norm(0, 0, 1),
               2 * dnorm(0) - 1 / sqrt(pi), tolerance = 1e-10)
})

test_that(".crps_sample reduces to |c - y| for a point-mass sample", {
  expect_equal(ErrorTracer:::.crps_sample(rep(5, 200), 3), 2, tolerance = 1e-10)
})

test_that(".crps_sample of a large normal sample ~ .crps_norm", {
  set.seed(1)
  x <- rnorm(20000)
  expect_equal(ErrorTracer:::.crps_sample(x, 0.3),
               ErrorTracer:::.crps_norm(0.3, 0, 1), tolerance = 0.02)
})

# ── mock et_prediction ───────────────────────────────────────────────────────

.mock_skill_pred <- function(draws, newdata, train_y) {
  model <- structure(
    list(data    = data.frame(y = train_y, x = seq_along(train_y)),
         formula = y ~ x),
    class = "et_model")
  structure(list(predictive_draws = draws, newdata = newdata, model = model),
            class = "et_prediction")
}

# ── et_skill_score ───────────────────────────────────────────────────────────

test_that("et_skill_score: an accurate, sharp model beats a wide climatology", {
  set.seed(2)
  n <- 10L; S <- 1000L
  y_true  <- rnorm(n, 0, 0.2)
  train_y <- rnorm(400, 0, 3)                       # wide, uninformative null
  draws   <- sapply(y_true, function(m) rnorm(S, m, 0.4))  # S x n, accurate+sharp
  nd      <- data.frame(x = seq_len(n), t = seq_len(n))
  pred    <- .mock_skill_pred(draws, nd, train_y)

  sk <- et_skill_score(pred, observed = data.frame(y = y_true), response_col = "y",
                       time_col = "t", null = "climatology")
  expect_true(all(c("crps_model", "crps_null", "skill", "skillful") %in% names(sk)))
  expect_gt(mean(sk$skill), 0)                      # model beats null
  expect_true(all(sk$skillful))
  fl <- attr(sk, "forecast_limit")
  expect_equal(fl$type, "lower_bound")              # never loses to null
})

test_that("et_skill_score flags a precise-but-biased forecast as unskillful", {
  set.seed(3)
  n <- 8L; S <- 800L
  train_y <- rnorm(400, 0, 5)                        # wide null that COVERS the obs
  y_true  <- rep(4, n)                               # within the climatology range
  draws   <- sapply(seq_len(n), function(i) rnorm(S, -4, 0.2))  # confident, biased
  nd      <- data.frame(x = seq_len(n), t = seq_len(n))
  pred    <- .mock_skill_pred(draws, nd, train_y)

  sk <- et_skill_score(pred, observed = data.frame(y = y_true), response_col = "y",
                       time_col = "t", null = "climatology")
  expect_lt(mean(sk$skill), 0)                      # loses to null
  expect_equal(attr(sk, "forecast_limit")$type, "observed")
})

test_that("random_walk null derives rw_sd/start from training when unspecified", {
  set.seed(4)
  n <- 6L; S <- 500L
  train_y <- cumsum(rnorm(50))                       # a random walk itself
  y_true  <- rnorm(n, tail(train_y, 1), 1)
  draws   <- sapply(y_true, function(m) rnorm(S, m, 1))
  pred    <- .mock_skill_pred(draws, data.frame(x = seq_len(n)), train_y)
  sk <- et_skill_score(pred, observed = data.frame(y = y_true),
                       response_col = "y", null = "random_walk")
  expect_equal(nrow(sk), n)
  expect_true(all(is.finite(sk$crps_null)))
})

# ── sustained forecast limit (regression: isolated dip must not set it) ──────
#
# Same defect class as shelf_life()'s first-exceedance bug: skill hovering near
# zero crosses by chance, and a bare first-crossing rule promotes one lead to
# "the forecast limit". Found on the real Kyoto/climatology comparison, whose
# mean skill is comfortably positive across the window.

.mock_skill_pred_with_dip <- function(bad_at, n = 10L, S = 1000L, seed = 11L) {
  set.seed(seed)
  train_y <- rnorm(400, 0, 3)                    # wide climatology
  y_true  <- rnorm(n, 0, 0.2)
  draws   <- sapply(seq_len(n), function(i) {
    if (i %in% bad_at) rnorm(S, y_true[i] + 12, 0.2)  # confident and wrong
    else               rnorm(S, y_true[i], 0.4)       # accurate and sharp
  })
  list(pred = .mock_skill_pred(draws, data.frame(x = seq_len(n), t = seq_len(n)),
                               train_y),
       y_true = y_true)
}

test_that("an isolated non-skillful lead does not set the forecast limit", {
  f  <- .mock_skill_pred_with_dip(bad_at = 4L)
  sk <- et_skill_score(f$pred, observed = data.frame(y = f$y_true),
                       response_col = "y", time_col = "t", null = "climatology")
  expect_false(sk$skillful[4])
  expect_true(all(sk$skillful[-4]))

  fl <- attr(sk, "forecast_limit")
  expect_equal(fl$type, "lower_bound")   # NOT "observed" at t = 4
  expect_true(is.na(fl$value))
  expect_equal(fl$n_below, 1L)
  expect_equal(fl$first_below, 4)        # the dip is reported, not hidden
  expect_equal(fl$min_run, 2L)
})

test_that("min_run = 1 restores the first-crossing behavior", {
  f  <- .mock_skill_pred_with_dip(bad_at = 4L)
  sk <- et_skill_score(f$pred, observed = data.frame(y = f$y_true),
                       response_col = "y", time_col = "t", null = "climatology",
                       min_run = 1L)
  fl <- attr(sk, "forecast_limit")
  expect_equal(fl$type, "observed")
  expect_equal(fl$value, 4)
})

test_that("a sustained run of non-skillful leads does set the limit", {
  f  <- .mock_skill_pred_with_dip(bad_at = c(6L, 7L, 8L))
  sk <- et_skill_score(f$pred, observed = data.frame(y = f$y_true),
                       response_col = "y", time_col = "t", null = "climatology")
  fl <- attr(sk, "forecast_limit")
  expect_equal(fl$type, "observed")
  expect_equal(fl$value, 6)              # first lead of the run, not the last
  expect_equal(fl$n_below, 3L)
})

test_that("min_run is honored for grouped predictions", {
  f1 <- .mock_skill_pred_with_dip(bad_at = 4L, seed = 11L)
  f2 <- .mock_skill_pred_with_dip(bad_at = c(6L, 7L), seed = 12L)
  plist <- structure(
    list(predictions = list(A = f1$pred, B = f2$pred), grouping = "sp"),
    class = "et_prediction_list")
  obs <- rbind(data.frame(sp = "A", y = f1$y_true),
               data.frame(sp = "B", y = f2$y_true))
  sk <- et_skill_score(plist, observed = obs, response_col = "y",
                       time_col = "t", null = "climatology")
  lims <- attr(sk, "forecast_limit_by_group")
  expect_equal(lims$A$type, "lower_bound")   # isolated dip
  expect_equal(lims$B$type, "observed")      # sustained run
  expect_equal(lims$B$value, 6)
})

# ── random-walk null: lead time from time_col ────────────────────────────────
#
# The null carries the last training value forward with a variance proportional
# to the time since it was observed. Its lead times used to be row numbers even
# when time_col was given, so uneven sampling made it too narrow or too wide.

# The training data carry the time column `t` only when train_t is given.
.mock_walk_pred <- function(train_y, new_t, train_t = NULL) {
  data <- data.frame(y = train_y)
  if (!is.null(train_t)) data$t <- train_t
  structure(list(
    predictive_draws = matrix(rnorm(20L * length(new_t)), 20L),
    newdata = data.frame(t = new_t),
    model   = structure(list(data = data, formula = y ~ 1), class = "et_model")),
    class = "et_prediction")
}

# The null's SD at every forecast row, read through the public function: a
# Normal(mu, s) forecast scores s * (2 * dnorm(0) - 1 / sqrt(pi)) against an
# observation equal to its own mean.
.null_sd <- function(pred, ..., start = tail(pred$model$data$y, 1)) {
  at_start <- data.frame(y = rep(start, nrow(pred$newdata)))
  et_skill_score(pred, at_start, null = "random_walk", ...)$crps_null /
    (2 * dnorm(0) - 1 / sqrt(pi))
}

test_that("random_walk SD follows the time elapsed, not the row number", {
  train_t  <- c(1, 2, 5, 6, 15, 16)
  train_y  <- c(0.3, 1.1, -0.4, 0.2, 2.9, 2.5)
  pred     <- .mock_walk_pred(train_y, new_t = c(17, 20, 29), train_t)
  expected <- sd(diff(train_y) / sqrt(diff(train_t))) * sqrt(c(1, 4, 13))
  expect_equal(.null_sd(pred, time_col = "t"), expected)

  y_new <- c(2, 4, -1)
  sk <- et_skill_score(pred, data.frame(y = y_new), time_col = "t",
                       null = "random_walk")
  expect_equal(sk$crps_null,
               mapply(ErrorTracer:::.crps_norm, y_new, 2.5, expected))

  # A forecast that starts nine steps after training is nine steps out.
  late <- .mock_walk_pred(train_y, new_t = 15:17, train_t = 1:6)
  expect_equal(.null_sd(late, time_col = "t"),
               sd(diff(train_y)) * sqrt(9:11))
})

test_that("random_walk is calibrated on walks sampled at uneven times", {
  # Known truth: SD 0.5 per unit of time. The null's 90% interval has to hold
  # 90% of the outcomes at every lead (Monte Carlo SE 0.008); counting rows as
  # steps covers 99%, 95%, 82% and 86% here.
  set.seed(20)
  gap_train <- rep(c(1, 1, 3, 1, 9), 12)
  gap_new   <- c(1, 3, 9, 1)
  train_t   <- cumsum(c(1, gap_train))
  new_t     <- max(train_t) + cumsum(gap_new)
  m         <- length(train_t)
  inside <- replicate(1500, {
    y    <- cumsum(rnorm(m + 4L, 0, 0.5 * sqrt(c(1, gap_train, gap_new))))
    pred <- .mock_walk_pred(y[seq_len(m)], new_t, train_t)
    abs(y[-seq_len(m)] - y[m]) <
      qnorm(0.95) * .null_sd(pred, time_col = "t")
  })
  expect_true(all(abs(rowMeans(inside) - 0.90) < 0.035))
})

test_that("random_walk is unchanged without time_col and with even steps", {
  set.seed(21)
  train_y <- cumsum(rnorm(40))
  y_new   <- train_y[40] + cumsum(rnorm(6))
  score   <- function(pred, ...) {
    et_skill_score(pred, data.frame(y = y_new), null = "random_walk",
                   ...)$crps_null
  }
  # The formula used up to 1.4.3, written out.
  old <- function(start, step_sd) vapply(1:6, function(i) {
    ErrorTracer:::.crps_norm(y_new[i], start, step_sd * sqrt(i))
  }, numeric(1))
  before <- old(train_y[40], sd(diff(train_y)))

  uneven <- .mock_walk_pred(train_y, 100 + c(1, 4, 5, 9, 10, 20),
                            cumsum(rep(c(1, 4), 20)))
  expect_identical(score(uneven), before)
  # A supplied start value belongs to the end of training, even when the last
  # training rows have no response.
  blank <- .mock_walk_pred(replace(train_y, 39:40, NA), 1:6)
  expect_identical(score(blank, rw_sd = 0.7, rw_start = train_y[38]),
                   old(train_y[38], 0.7))
  unit <- .mock_walk_pred(train_y, 2021:2026, 1981:2020)
  expect_identical(score(unit, time_col = "t"), before)
  for (step in c(2, 1 / 12)) {
    even <- .mock_walk_pred(train_y, 2000 + step * (1:6), 2000 - step * (39:0))
    expect_equal(score(even, time_col = "t"), before, tolerance = 1e-10)
  }
})

test_that("random_walk sorts the training rows and reads a missing year as a gap", {
  train_y <- c(1, 3, 2, 5, 4, 6)
  sorted  <- .mock_walk_pred(train_y, new_t = c(7, 9), train_t = 1:6)
  o       <- c(4, 1, 6, 3, 2, 5)
  mixed   <- .mock_walk_pred(train_y[o], new_t = c(7, 9), train_t = (1:6)[o])
  expect_equal(.null_sd(mixed, time_col = "t", start = 6),
               .null_sd(sorted, time_col = "t"))

  gap <- .mock_walk_pred(replace(train_y, 3, NA), c(7, 9), train_t = 1:6)
  expect_equal(.null_sd(gap, time_col = "t"),
               sd(c(2, 2 / sqrt(2), -1, 2)) * sqrt(c(1, 3)))
  # No response in the last year: the walk starts from the year before it.
  short <- .mock_walk_pred(replace(train_y, 6, NA), c(7, 9), train_t = 1:6)
  expect_equal(.null_sd(short, time_col = "t", start = 4),
               sd(diff(train_y[1:5])) * sqrt(c(2, 4)))
})

test_that("rw_sd is per unit of time_col and rw_start_time sets the start", {
  # Two years per step: training ends in 2000, forecasts are 2 and 4 years out.
  pred <- .mock_walk_pred(c(1, 3, 2, 5, 4), new_t = c(2002, 2004),
                          train_t = seq(1992, 2000, by = 2))
  expect_equal(.null_sd(pred, time_col = "t", rw_sd = 0.5),
               0.5 * sqrt(c(2, 4)))
  expect_equal(.null_sd(pred, time_col = "t", rw_sd = 0.5,
                        rw_start_time = 2001), 0.5 * sqrt(c(1, 3)))
  expect_equal(.null_sd(pred, rw_sd = 0.5), 0.5 * sqrt(1:2))   # per row

  # A time_col that already holds lead times starts at zero.
  leads <- .mock_walk_pred(c(1, 3, 2, 5, 4), new_t = c(1, 4, 13))
  expect_equal(.null_sd(leads, time_col = "t", rw_sd = 0.5, rw_start_time = 0),
               0.5 * sqrt(c(1, 4, 13)))
  expect_error(.null_sd(leads, time_col = "t", rw_sd = 0.5,
                        rw_start_time = 1:3), "single time")
})

test_that("unknown training times: even forecasts are assumed to follow on", {
  train_y <- c(1, 3, 2, 5, 4)
  yearly  <- .mock_walk_pred(train_y, new_t = 2021:2023)
  expect_message(s <- .null_sd(yearly, time_col = "t"),
                 "one step before the first forecast")
  expect_identical(s, .null_sd(yearly))
  # Calendar months are 28 to 31 days long, which still counts as even.
  monthly <- .mock_walk_pred(train_y, seq(as.Date("2021-01-15"), by = "month",
                                          length.out = 6))
  expect_message(s <- .null_sd(monthly, time_col = "t"), "one step before")
  expect_equal(s, sd(diff(train_y)) * sqrt(1:6), tolerance = 0.05)
})

test_that("unknown training times: uneven forecasts stop and say what to supply", {
  mu   <- matrix(rnorm(300), 100)
  pred <- as_et_prediction(mu + rnorm(300), mu, response_col = "y",
                           training_response = c(1, 3, 2, 5, 4),
                           newdata = data.frame(t = c(2021, 2024, 2033)))
  expect_error(.null_sd(pred, time_col = "t"), "supply rw_start_time")
  expect_error(.null_sd(pred, time_col = "t", rw_start_time = 2020),
               "Supply rw_sd")
  expect_equal(.null_sd(pred, time_col = "t", rw_start_time = 2020,
                        rw_sd = 0.5), 0.5 * sqrt(c(1, 4, 13)))
  # The climatology null has no lead time, so it needs none of this.
  expect_length(capture_messages(
    et_skill_score(pred, data.frame(y = 1:3), time_col = "t")), 0L)
})

test_that("a time_col without times counts rows, and says so", {
  train_y <- c(1, 3, 2, 5, 4)
  pred    <- .mock_walk_pred(train_y, new_t = c("early", "middle", "late"))
  rows    <- sd(diff(train_y)) * sqrt(1:3)
  expect_message(s <- .null_sd(pred, time_col = "t"), "not a number or a date")
  expect_equal(s, rows)
  expect_message(s <- .null_sd(pred, time_col = "typo"),
                 "not a column of newdata")
  expect_equal(s, rows)
  expect_length(capture_messages(.null_sd(pred)), 0L)
  expect_error(.null_sd(pred, rw_start_time = 3), "needs time_col")
})

test_that("random_walk stops when a forecast has no lead time or times repeat", {
  y <- c(1, 3, 2, 5, 4)
  expect_error(.null_sd(.mock_walk_pred(y, 5:7, 1:5), time_col = "t"),
               "1 forecast row\\(s\\) are not later")
  expect_error(.null_sd(.mock_walk_pred(y, c(6, NA), 1:5), time_col = "t"),
               "missing in 1 forecast")
  # Several units per time are not one walk, unless the caller describes it.
  panel <- .mock_walk_pred(y, new_t = 4:5, train_t = c(1, 1, 2, 2, 3))
  expect_error(.null_sd(panel, time_col = "t"), "one series")
  expect_equal(.null_sd(panel, time_col = "t", rw_sd = 0.5, rw_start = 4),
               0.5 * sqrt(1:2))
})

test_that("random_walk measures dates in days and date-times in seconds", {
  y       <- c(1, 3, 2, 5)
  train_d <- as.Date("2020-06-01") + c(0, 10, 40, 45)
  new_d   <- as.Date("2020-06-01") + c(50, 90)
  walk    <- sd(diff(y) / sqrt(c(10, 30, 5))) * sqrt(c(5, 45))
  dates   <- .mock_walk_pred(y, new_d, train_d)
  stamps  <- .mock_walk_pred(y, as.POSIXct(new_d), as.POSIXct(train_d))
  expect_equal(.null_sd(dates, time_col = "t"), walk)
  expect_equal(.null_sd(stamps, time_col = "t"), walk)   # same walk, other unit
  expect_equal(.null_sd(dates, time_col = "t", rw_sd = 0.1),
               0.1 * sqrt(c(5, 45)))
  mixed <- .mock_walk_pred(y, new_d, as.POSIXct(train_d))
  expect_error(.null_sd(mixed, time_col = "t"), "must be a date")
})

test_that("each group's random walk uses its own training times", {
  a   <- .mock_walk_pred(c(1, 3, 2, 5), c(11, 12), train_t = c(1, 2, 5, 10))
  b   <- .mock_walk_pred(c(0, 2, 1, 1.5), c(11, 12), train_t = 1:4)
  obs <- data.frame(g = rep(c("A", "B"), each = 2), y = c(4, 6, 1, 3))
  score <- function(a, b) {
    both <- structure(list(predictions = list(A = a, B = b), grouping = "g"),
                      class = "et_prediction_list")
    et_skill_score(both, obs, time_col = "t", null = "random_walk")
  }
  alone <- function(p, y) {
    et_skill_score(p, data.frame(y = y), time_col = "t",
                   null = "random_walk")$crps_null
  }
  expect_equal(score(a, b)$crps_null, c(alone(a, c(4, 6)), alone(b, c(1, 3))))

  # An assumption shared by every group is reported once.
  a$model$data$t <- b$model$data$t <- NULL
  expect_length(capture_messages(score(a, b)), 1L)
})

# ── shelf_life() skill gate + default response_scale ─────────────────────────

.mock_shelf_pred <- function(widths, train_y, times = seq_along(widths)) {
  n <- length(widths)
  ci <- data.frame(row_id = seq_len(n), ci_level = 0.90,
                   lower = -widths / 2, median = 0, upper = widths / 2,
                   width = widths, stringsAsFactors = FALSE)
  model <- structure(list(data = data.frame(y = train_y, x = seq_along(train_y)),
                          formula = y ~ x), class = "et_model")
  structure(list(credible_intervals = ci,
                 newdata = data.frame(x = seq_len(n), t = times),
                 model = model),
            class = "et_prediction")
}

test_that("shelf_life skill gate turns precise-but-unskillful periods uninformative", {
  pred <- .mock_shelf_pred(widths = rep(0.2, 6), train_y = rnorm(100, 0, 2))
  # all precise (narrow CI vs range ~ several units)
  sl_prec <- shelf_life(pred, response_scale = c(-3, 3), ci_level = 0.90)
  expect_true(all(sl_prec$informative))

  skill_df <- data.frame(obs_id = 1:6, skillful = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))
  sl_gate  <- shelf_life(pred, response_scale = c(-3, 3), ci_level = 0.90,
                         skill = skill_df)
  expect_equal(sl_gate$informative, c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))
})

test_that("shelf_life defaults response_scale to the training response range", {
  train_y <- c(-4, 10, rnorm(50))
  pred <- .mock_shelf_pred(widths = rep(0.5, 4), train_y = train_y)
  sl <- suppressMessages(shelf_life(pred, ci_level = 0.90))   # no response_scale
  expect_equal(unique(sl$plausible_range), diff(range(train_y)), tolerance = 1e-8)
})
