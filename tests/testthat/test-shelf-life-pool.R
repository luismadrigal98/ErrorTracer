# Pooling shelf lives across forecast origins (ErrorTracer 1.3.1).
#
# R1 (MEE-26-05-477, L195): "determining the forecast limit from one forecast is
# a really bad idea. How does this package handle averaging over repeated
# forecasts and the need to index both start time and lead time?"
#
# The statistical point these tests pin: with right-censored origins, the naive
# mean/median of the OBSERVED horizons is biased low, because the origins that
# get censored are exactly the ones with long horizons. Kaplan-Meier uses the
# censored origins as partial information instead of discarding them.

test_that("censoring is not silently dropped", {
  h <- data.frame(lead     = c(2, 3, 2, 3, 5),
                  censored = c(FALSE, FALSE, FALSE, FALSE, TRUE))
  out <- et_shelf_life_pool(h)
  expect_equal(out$n_origins, 5)
  expect_equal(out$n_observed, 4)
  expect_equal(out$n_censored, 1)
})

test_that("all-censored is reported as a result, not a failure", {
  h <- data.frame(lead = c(16, 13, 11, 8, 5), censored = rep(TRUE, 5))
  out <- et_shelf_life_pool(h)
  expect_equal(out$n_censored, 5)
  expect_true(is.na(out$median_lead))
  expect_match(out$method, "all origins censored", fixed = TRUE)
})

test_that("Kaplan-Meier does not fall below the naive observed median", {
  skip_if_not_installed("survival")
  # Long horizons censored: the naive median of observed values is 2, but the
  # censored origins say the true horizon is at least 9, 10, 11.
  h <- data.frame(lead     = c(2, 2, 3, 9, 10, 11),
                  censored = c(FALSE, FALSE, FALSE, TRUE, TRUE, TRUE))
  out <- et_shelf_life_pool(h)
  expect_identical(out$method, "kaplan-meier")
  naive <- stats::median(h$lead[!h$censored])
  expect_gte(out$median_lead, naive)
})

test_that("with no censoring the pooled median equals the plain median", {
  skip_if_not_installed("survival")
  h <- data.frame(lead = c(2, 3, 4, 5, 6), censored = rep(FALSE, 5))
  out <- et_shelf_life_pool(h)
  expect_equal(out$median_lead, stats::median(h$lead))
})

test_that("groups are summarized separately", {
  h <- data.frame(
    group    = rep(c("DM", "PP"), each = 5),
    lead     = c(16, 13, 11, 8, 5,  2, 3, 2, 3, 3),
    censored = c(rep(TRUE, 5),      rep(FALSE, 5))
  )
  out <- et_shelf_life_pool(h)
  expect_equal(nrow(out), 2)
  dm <- out[out$group == "DM", ]
  pp <- out[out$group == "PP", ]
  expect_true(is.na(dm$median_lead))     # never reached a horizon
  expect_equal(pp$median_lead, 3)
})

test_that("a list of shelf_life objects is accepted", {
  # Build two minimal et_shelf_life objects by hand: one crossing, one not.
  mk <- function(ratios) {
    df <- data.frame(obs_id = seq_along(ratios), time = seq_along(ratios),
                     ci_width = ratios, plausible_range = 1, ratio = ratios,
                     informative = ratios < 1)
    hor <- ErrorTracer:::.compute_horizon(df, threshold = 1, min_slope = 1e-4,
                                          min_run = 2L)
    structure(df, class = c("et_shelf_life", "data.frame"), horizon = hor)
  }
  crossing <- mk(c(0.5, 0.6, 1.2, 1.3, 1.4))   # sustained from lead 3
  flat     <- mk(rep(0.5, 5))                  # never crosses
  out <- et_shelf_life_pool(list(a = crossing, b = flat))
  expect_equal(out$n_origins, 2)
  expect_equal(out$n_observed, 1)
  expect_equal(out$n_censored, 1)
})

test_that("empty input errors rather than returning a bare NA", {
  expect_error(et_shelf_life_pool(data.frame(lead = numeric(0),
                                             censored = logical(0))),
               "No forecast origins")
})

# ── Lead time is time, not rows ─────────────────────────────────────────────

# A shelf life with a known ratio per forecast, from draws made outside brms.
.limit <- function(time, ratio, train = NULL) {
  n <- 2000
  y <- vapply(ratio, function(w) {
    stats::qnorm((sample(n) - 0.5) / n, 0, w / (2 * stats::qnorm(0.95)))
  }, numeric(n))
  p <- as_et_prediction(y, matrix(0, n, length(time)),
                        newdata = data.frame(when = time))
  if (!is.null(train)) p$model$data <- data.frame(when = train)
  suppressMessages(shelf_life(p, response_scale = c(0, 1), threshold = 1,
                              time_col = "when"))
}
.uneven <- c(1, 2, 9, 10)

test_that("the lead runs from the last training observation, in units of time", {
  set.seed(1)
  crossing <- c(0.5, 0.6, 1.2, 1.3)
  origins  <- lapply(2000:2004, function(o) {
    .limit(o + .uneven, crossing, train = (o - 5):o)
  })
  expect_equal(attr(origins[[1]], "origin"), 2000)
  out <- et_shelf_life_pool(origins)
  expect_equal(c(out$median_lead, out$min_lead, out$max_lead), c(9, 9, 9))
  # A censored origin counts to its last forecast, in the same units.
  open <- .limit(2000 + .uneven, rep(0.5, 4), train = 1995:2000)
  expect_equal(.as_horizon_frame(list(open))$lead, 10)
  # Dates: days, whatever units a difference of dates would print in.
  day <- as.Date("2020-01-01")
  dated <- .limit(day + c(30, 60, 100), c(0.5, 1.2, 1.3), train = day - 1:3 + 1)
  expect_equal(.as_horizon_frame(list(dated))$lead, 60)
})

test_that("an unknown origin is supplied, assumed from even spacing, or an error", {
  set.seed(1)
  crossing <- c(0.5, 0.6, 1.2, 1.3)
  uneven   <- list(.limit(2000 + .uneven, crossing), .limit(2001 + .uneven, crossing))
  expect_error(et_shelf_life_pool(uneven), "origin_time")
  expect_equal(et_shelf_life_pool(uneven, origin_time = 2000:2001)$median_lead, 9)
  expect_error(et_shelf_life_pool(uneven, origin_time = 2000), "one time per element")
  expect_error(et_shelf_life_pool(uneven, origin_time = c(2000, 2005)),
               "not before its first forecast")
  even <- list(.limit(2000 + c(5, 10, 15, 20), crossing))
  expect_message(out <- et_shelf_life_pool(even), "one step after training")
  expect_equal(out$median_lead, 15)
})
