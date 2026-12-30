# tests/testthat/test-time-steps.R
#
# ar() / ma() terms on unevenly sampled series. brms uses the time variable only
# to order the rows, so a gap of nine years counted as one step in the fit and in
# the forecast. et_fit() and et_predict() now put the series on its time grid
# (R/time_steps.R). Pinned here:
#   - which steps are added, and that a series without gaps is not touched;
#   - the fit against the exact posterior of a gapped AR(1), without Stan;
#   - the forecast against the closed form at uneven leads;
#   - the pointwise likelihood behind LOO against matrix algebra.
#
# Runtime: one Stan model, ~1 min.

skip_if_not_installed("brms")

quiet <- function(expr) suppressMessages(suppressWarnings(expr))
said  <- function(expr) paste(capture_messages(expr), collapse = " ")

.years <- setdiff(1980:2005, c(2001, 2002, 2004))
.gappy <- data.frame(
  year = .years,
  x    = seq_along(.years) / 10,
  z    = factor(rep(c("a", "b"), length.out = length(.years))),
  y    = sin(.years)
)
.f <- y ~ x + z + ar(time = year, p = 1)

expect_untouched <- function(formula, data, ...) {
  out <- quiet(.training_series(formula, data, ...))
  expect_identical(out$formula, formula)
  expect_identical(out$data, data)
}

# ── The step ────────────────────────────────────────────────────────────────

test_that("the time step is recognized for calendars with steps missing", {
  set.seed(1)
  start <- as.Date("1990-01-15")
  for (by in c("day", "week", "month", "quarter", "year")) {
    every <- as.numeric(seq(start, by = by, length.out = 40))
    keep  <- sort(c(1, 1 + sample(39, 20)))
    gaps  <- diff(every[keep])
    step  <- .time_step(gaps)
    expect_equal(round(gaps / step), diff(keep), info = by)
  }
  expect_equal(.time_step(rep(2, 9)), 2)                  # every second year
  expect_equal(.time_step(rep(c(2, 3), 6)), 1)            # neither gap is a step
  expect_equal(.time_step(c(1, 1, 3, 1, 9)), 1)
})

test_that("irregular times have no step", {
  set.seed(2)
  expect_null(.time_step(diff(sort(runif(30, 0, 30)))))
  # Scattered dates always fit a daily grid, but almost all of it is unobserved.
  expect_null(.time_step(diff(sort(sample(900, 30)))))
  expect_null(.time_step(numeric(0)))
})

# ── What et_fit() hands to brms ─────────────────────────────────────────────

test_that("absent steps are added to the training series", {
  out   <- quiet(.training_series(.f, .gappy))
  added <- out$data[is.na(out$data$y), ]
  expect_equal(sort(added$year), c(2001, 2002, 2004))
  expect_equal(out$n_absent, 3L)
  expect_equal(added$x, rep(mean(.gappy$x), 3))           # keeps brms's centering
  expect_equal(deparse(out$formula),
               "y | mi() ~ x + z + ar(time = year, p = 1)")
  expect_match(said(.training_series(.f, .gappy)), "skips 3 of the 26 steps")
})

test_that("a series without gaps, or without a usable time, is untouched", {
  even <- transform(.gappy, year = seq_along(year))
  expect_untouched(.f, even)
  expect_identical(said(.training_series(.f, even)), "")
  expect_untouched(.f, transform(.gappy, year = 2 * seq_along(year)))
  expect_untouched(.f, .gappy, time_gaps = "ignore")
  expect_untouched(y ~ x + ar(p = 1), .gappy)
  expect_untouched(y ~ x, .gappy)
  expect_untouched(.f, transform(.gappy, year = factor(year)))
})

test_that("absent steps can be listed with a missing response", {
  full   <- merge(data.frame(year = 1980:2005), .gappy, all.x = TRUE)
  full$x <- seq_len(26)
  full$z <- factor(rep(c("a", "b"), 13))
  out    <- quiet(.training_series(.f, full))
  expect_equal(nrow(out$data), 26L)
  expect_equal(out$data$x, full$x)                        # own predictors kept
  # Outside the observed span they would only move the start of the series.
  full$y[c(1, 2, 26)] <- NA
  expect_equal(range(quiet(.training_series(.f, full))$data$year), c(1982, 2003))
})

test_that("a row with a missing predictor becomes an absent step", {
  .gappy$x[5] <- NA
  out <- quiet(.training_series(.f, .gappy))
  expect_equal(out$n_absent, 4L)
  expect_true(1984 %in% out$data$year[is.na(out$data$y)])
})

test_that("observed rows enter a filled fit exactly as before", {
  .gappy$k <- rep(1:3, length.out = 23)
  design <- function(formula, data) {
    d <- brms::make_standata(brms::bf(formula), data = data)
    seen <- setdiff(seq_len(d$N), d$Jmi)
    unname(d$X[seen, , drop = FALSE])
  }
  # A mean of k would be a level of its own, seen in no observed row.
  for (rhs in c("x * z", "factor(k)", "log(x) + x", "k + mo(k)")) {
    f   <- stats::as.formula(paste("y ~", rhs, "+ ar(time = year, p = 1)"))
    out <- quiet(.training_series(f, .gappy))
    expect_equal(out$n_absent, 3L, info = rhs)
    expect_equal(design(out$formula, out$data), design(f, .gappy), info = rhs)
  }
  # These are computed from all rows, so added ones would change them.
  for (rhs in c("scale(x)", "poly(x, 2)", "s(x)")) {
    f <- stats::as.formula(paste("y ~", rhs, "+ ar(time = year, p = 1)"))
    expect_untouched(f, .gappy)
    expect_match(said(.training_series(f, .gappy)), "computed from all rows")
  }
})

test_that("a filled fit keeps the default priors of the series as supplied", {
  # brms scales its defaults on the response, and with a missing value in it
  # falls back to student_t(3, 0, 2.5): 1500 would be 600 prior SDs away.
  big <- transform(.gappy, y = 1500 + 100 * y)
  own <- c(brms::set_prior("normal(0, 9)", class = "b", coef = "x"),
           brms::set_prior("normal(0, 0.5)", class = "ar"))
  used <- function(m) {
    p <- brms::prior_summary(m$fit)
    sort(paste(p$class, p$coef, p$prior))
  }
  for (prior in list(NULL, own)) {                   # empty = TRUE: no sampling
    row  <- quiet(et_fit(.f, big, priors = prior, time_gaps = "ignore",
                         empty = TRUE))
    fill <- quiet(et_fit(.f, big, priors = prior, empty = TRUE))
    expect_equal(nrow(fill$fit$data), 26L)
    expect_identical(used(fill), used(row))
    expect_true(any(grepl("Intercept  student_t(3, 15", used(fill), fixed = TRUE)))
  }
})

test_that("groups are filled one by one, on one common step", {
  d <- rbind(data.frame(site = "A", t = c(1, 3, 5, 9), y = 1:4),
             data.frame(site = "B", t = c(2, 3, 4, 7), y = 5:8))
  out   <- quiet(.training_series(y ~ ar(time = t, gr = site, p = 1), d))
  added <- out$data[is.na(out$data$y), ]
  expect_equal(added$t[added$site == "A"], c(2, 4, 6, 7, 8))
  expect_equal(added$t[added$site == "B"], c(5, 6))
})

test_that("series that cannot be filled are left alone, with a warning", {
  for (f in list(y ~ x + ar(time = year, p = 2), y ~ x + ma(time = year),
                 y ~ x + ar(time = year, cov = TRUE),
                 y ~ me(x, x) + ar(time = year), y | weights(x) ~ ar(time = year))) {
    expect_untouched(f, .gappy)
    expect_match(said(.training_series(f, .gappy)), "treated as a single step")
  }
  expect_untouched(.f, .gappy, brm_args = list(family = stats::gaussian("log")))
  set.seed(3)
  scattered <- data.frame(year = sort(sample(900, 23)), x = 1, z = "a", y = 1)
  expect_untouched(.f, scattered)
  expect_match(said(.training_series(.f, scattered)), "one regular step")
})

# ── What et_predict() hands to brms ─────────────────────────────────────────

test_that("a fit that counted rows also forecasts by row", {
  # Its sigma is inflated by the training gaps: accumulated over every step
  # between the forecasts, it would give intervals that fit neither scale.
  ahead <- data.frame(year = c(2006, 2010), x = 0, z = "a", y = NA)
  for (p in 1:2) {
    f    <- stats::as.formula(sprintf("y ~ x + z + ar(time = year, p = %d)", p))
    fit  <- quiet(et_fit(f, .gappy, time_gaps = "ignore", empty = TRUE))$fit
    out  <- quiet(.forecast_series(fit, .gappy, ahead))
    expect_equal(out$data, rbind(.gappy, ahead))
    expect_equal(out$forecast, 24:25)
    text <- said(.forecast_series(fit, .gappy, ahead))
    expect_match(text, "its forecast counts rows too")
    expect_equal(grepl("Refit", text), p == 1)       # ar(p = 2) cannot be filled
  }
  # Without gaps in training there is one scale, whatever the order.
  even <- transform(.gappy, year = 1983:2005)
  fit  <- quiet(et_fit(y ~ x + z + ar(time = year, p = 2), even, empty = TRUE))$fit
  out  <- .forecast_series(fit, even, ahead)
  expect_equal(out$data$year[-out$forecast], c(even$year, 2007:2009))
  expect_equal(out$data$year[out$forecast], c(2006, 2010))
})

# ── One gapped AR(1): fit, forecast and likelihood against exact answers ────

if (requireNamespace("covr", quietly = TRUE) && covr::in_covr()) {
  Sys.setenv(NOT_CRAN = "true")
}
skip_on_cran()

.t <- cumsum(c(1, rep(c(1, 1, 3, 1, 9), 6)))              # 31 of 91 steps
set.seed(12)
.e <- numeric(max(.t))
.e[1] <- rnorm(1)
for (i in 2:length(.e)) .e[i] <- 0.9 * .e[i - 1] + rnorm(1)
.train <- data.frame(t = .t, x = rnorm(length(.t)))
.train$y <- 1 + 2 * .train$x + .e[.t]
.train <- .train[sample(nrow(.train)), ]                  # order must not matter
.lead <- c(1, 4, 13, 14, 26)
.new  <- data.frame(t = max(.t) + .lead, x = rnorm(5))

.prior <- c(brms::set_prior("normal(0, 5)", class = "b"),
            brms::set_prior("normal(0, 5)", class = "Intercept"),
            brms::set_prior("student_t(3, 0, 2.5)", class = "sigma"),
            brms::set_prior("normal(0, 0.5)", class = "ar"))
.fit <- quiet(et_fit(y ~ x + ar(time = t, p = 1), data = .train, priors = .prior,
                     chains = 4L, iter = 2500L, warmup = 1000L, cores = 2L,
                     seed = 1L))
.draws <- as.matrix(.fit$fit, variable = c("b_Intercept", "b_x", "ar[1]", "sigma"))

test_that("only the brms fit sees the added steps", {
  expect_identical(.fit$data, .train)
  expect_equal(nrow(.fit$fit$data), max(.t))
  expect_equal(sum(is.na(.fit$fit$data$y)), max(.t) - length(.t))
  expect_false(grepl("mi()", paste(deparse(.fit$formula), collapse = ""),
                     fixed = TRUE))
})

test_that("the posterior is that of the exact likelihood of the gapped series", {
  # Residual covariance of the observed steps, coefficients integrated out in
  # closed form, phi and sigma on a grid.
  d  <- .train[order(.train$t), ]
  X  <- cbind(1, d$x - mean(d$x))
  P  <- 25 * tcrossprod(X)
  phi   <- seq(0, 1.05, length.out = 106)
  sigma <- exp(seq(log(0.4), log(2.5), length.out = 50))
  lp <- matrix(-Inf, length(phi), length(sigma))
  for (i in seq_along(phi)) {
    L <- outer(seq_len(max(d$t)), seq_len(max(d$t)),
               function(r, c) ifelse(r >= c, phi[i]^(r - c), 0))[d$t, ]
    V <- tcrossprod(L)
    for (j in seq_along(sigma)) {
      U <- tryCatch(chol(sigma[j]^2 * V + P), error = function(e) NULL)
      if (is.null(U)) next
      lp[i, j] <- -sum(log(diag(U))) -
        sum(backsolve(U, d$y, transpose = TRUE)^2) / 2 +
        dnorm(phi[i], 0, 0.5, log = TRUE) +
        dt(sigma[j] / 2.5, 3, log = TRUE) + log(sigma[j])
    }
  }
  w <- exp(lp - max(lp))
  w <- w / sum(w)
  sd_phi   <- sqrt(sum(rowSums(w) * phi^2) - sum(rowSums(w) * phi)^2)
  sd_sigma <- sqrt(sum(colSums(w) * sigma^2) - sum(colSums(w) * sigma)^2)
  expect_lt(abs(mean(.draws[, "ar[1]"]) - sum(rowSums(w) * phi)), 0.2 * sd_phi)
  expect_lt(abs(mean(.draws[, "sigma"]) - sum(colSums(w) * sigma)), 0.2 * sd_sigma)
  expect_equal(sd(.draws[, "ar[1]"]), sd_phi, tolerance = 0.15)
})

# Each predictive draw, centered and scaled by the k-step forecast distribution of
# its own parameter draw, is standard normal when the lead is k steps.
scaled_draws <- function(pred, lead) {
  end   <- which.max(.train$t)
  last  <- .train$y[end] - .draws[, 1] - .draws[, 2] * .train$x[end]
  vapply(seq_along(lead), function(i) {
    k    <- lead[i]
    mean <- .draws[, 1] + .draws[, 2] * .new$x[i] + .draws[, 3]^k * last
    var  <- .draws[, 4]^2 * rowSums(outer(.draws[, 3]^2, seq_len(k) - 1, "^"))
    (pred$posterior_predict[, i] - mean) / sqrt(var)
  }, numeric(nrow(.draws)))
}

test_that("forecasts span the time between them, not the rows", {
  pred <- quiet(et_predict(.fit, .new, seed = 1L))
  z    <- scaled_draws(pred, .lead)
  expect_lt(max(abs(colMeans(z))) * sqrt(nrow(z)), 4)
  expect_equal(apply(z, 2, sd), rep(1, 5), tolerance = 0.05)
  # Rows in any order, and whatever the predictors of the steps in between.
  back <- quiet(et_predict(.fit, .new[5:1, ], seed = 1L))
  expect_equal(back$posterior_predict[, 5:1], pred$posterior_predict)

  # Counting rows, the last forecast is 5 steps ahead instead of 26.
  by_row <- .fit
  by_row$time_gaps <- "ignore"
  z <- scaled_draws(quiet(et_predict(by_row, .new, seed = 1L)), 1:5)
  expect_equal(apply(z, 2, sd), rep(1, 5), tolerance = 0.05)
})

test_that("forecast times that cannot be placed are reported", {
  odd <- function(times) {
    .new$t <- times
    said(et_predict(.fit, .new, n_draws = 50))
  }
  expect_match(odd(.new$t + 0.5), "not a whole number of training steps")
  expect_match(odd(replace(.new$t, 5, NA)), "partly missing")
  expect_error(quiet(et_predict(.fit, .new[c(1, 1), ], n_draws = 50)), "unique")
})

test_that("a step inside a training gap is predicted from the step before it", {
  expect_equal(.t[3:4], c(3, 6))                      # so 5 is two steps on
  pred <- quiet(et_predict(.fit, data.frame(t = 5, x = 0), seed = 1L))
  last <- .train[.train$t == 3, ]
  mean <- .draws[, 1] + .draws[, 3]^2 * (last$y - .draws[, 1] - .draws[, 2] * last$x)
  z    <- (pred$posterior_predict[, 1] - mean) /
    (.draws[, 4] * sqrt(1 + .draws[, 3]^2))
  expect_lt(abs(mean(z)) * sqrt(length(z)), 4)
  expect_equal(sd(z), 1, tolerance = 0.05)
})

test_that("LOO uses the likelihood of the observed rows", {
  ll <- .log_lik_over_gaps(.fit$fit)
  d  <- .train[order(.train$t), ]
  expect_equal(ncol(ll), nrow(d))
  L <- function(phi) outer(seq_len(max(d$t)), seq_len(max(d$t)),
                           function(r, c) ifelse(r >= c, phi^(r - c), 0))[d$t, ]
  for (s in c(1, 2000, 6000)) {
    U <- chol(.draws[s, 4]^2 * tcrossprod(L(.draws[s, 3])))
    z <- backsolve(U, d$y - .draws[s, 1] - .draws[s, 2] * d$x, transpose = TRUE)
    expect_equal(ll[s, ], dnorm(z, log = TRUE) - log(diag(U)))
  }
  expect_true(is.finite(quiet(et_diagnose(.fit))$loo$elpd_loo))
})
