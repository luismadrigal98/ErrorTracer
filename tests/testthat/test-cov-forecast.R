# Forecasts of ar(cov = TRUE) and its kin have to start from the last observations.
# brms draws the residuals of new rows around zero in this form, whatever came before.

quiet <- function(expr) suppressMessages(suppressWarnings(expr))

test_that("lag correlations are those of the ARMA process", {
  for (m in list(c(0.9, 0), c(0, 0.5), c(0.7, 0.4), c(-0.5, 0.3))) {
    r <- .lag_correlation("arma", ar = m[1], ma = m[2])(0:4)
    expect_equal(r / r[1], as.numeric(stats::ARMAacf(m[1], m[2], 4)))
  }
  expect_equal(.lag_correlation("cosy", cosy = 0.3)(0:2), c(1, 0.3, 0.3))
})

test_that("the residual k steps ahead has the exact AR(1) mean and variance", {
  set.seed(1)
  S <- 20000
  z <- cbind(matrix(rnorm(4 * S), S), 6)
  k <- c(1, 3, 6)                                     # with gaps between forecasts
  r <- .conditional_residuals(z, 1:5, 5 + k,
                              rep(list(.lag_correlation("arma", ar = 0.9)), S))
  expect_equal(colMeans(r), 0.9^k * 6, tolerance = 0.01)
  expect_equal(apply(r, 2, var), (1 - 0.9^(2 * k)) / (1 - 0.81), tolerance = 0.05)
  expect_equal(cov(r[, 1], r[, 2]), 0.9^2, tolerance = 0.05)   # one path
})

test_that("the student conditional is the multivariate t one", {
  # One training residual of 3, nu = 5: location phi * 3, nu + 1 degrees of freedom
  # and the innovation scale times (nu + 9 (1 - phi^2)) / (nu + 1).
  set.seed(1)
  S <- 40000
  r <- .conditional_residuals(matrix(3, S, 1), 1, 2,
                              rep(list(.lag_correlation("arma", ar = 0.6)), S),
                              nu = rep(5, S))
  probs <- c(0.05, 0.25, 0.5, 0.75, 0.95)
  exact <- 1.8 + stats::qt(probs, 6) * sqrt((5 + 9 * 0.64) / 6)
  expect_equal(unname(stats::quantile(r, probs)), exact, tolerance = 0.03)
})

# Two series in shuffled rows; the last residual of each is far from zero.
.two_series <- function(count = FALSE) {
  set.seed(2)
  d <- do.call(rbind, lapply(c("a", "b"), function(k) {
    u <- as.numeric(stats::arima.sim(list(ar = 0.8), 40))
    u[40] <- if (k == "a") 6 else -4
    data.frame(g = k, t = 1:40, x = rnorm(40), u = u)
  }))
  d$y <- if (count) rpois(80, exp(1.5 + 0.4 * d$u)) else 0.5 * d$x + d$u
  d[sample(80), ]
}
.ahead <- data.frame(g = rep(c("b", "a"), each = 3), t = rep(c(41, 42, 46), 2), x = 0)
.k     <- c(1, 2, 6)

test_that("a gaussian ar(cov = TRUE) forecast continues each series", {
  skip_on_cran()
  skip_if_not_installed("brms")
  d   <- .two_series()
  m   <- quiet(et_fit(y ~ x + ar(t, g, cov = TRUE), data = d, chains = 1,
                      iter = 1500, seed = 1))
  p   <- quiet(et_predict(m, .ahead, seed = 1))
  b   <- as.matrix(m$fit)
  phi <- b[, "ar[1]"]
  # Exact conditional mean and variance, draw by draw; t = 46 is six steps ahead.
  last  <- function(g) {
    r <- d[d$g == g & d$t == 40, ]
    r$y - b[, "b_Intercept"] - b[, "b_x"] * r$x
  }
  mean_ <- cbind(outer(phi, .k, "^") * last("b"), outer(phi, .k, "^") * last("a")) +
    b[, "b_Intercept"]
  var_  <- b[, "sigma"]^2 * (1 - outer(phi, 2 * .k, "^")) / (1 - phi^2)
  total <- colMeans(cbind(var_, var_)) + apply(mean_, 2, var)
  expect_lt(max(abs(colMeans(p$posterior_predict) - colMeans(mean_)) / sqrt(total)),
            0.12)
  expect_equal(apply(p$posterior_predict, 2, var), total, tolerance = 0.2)
  # Not the marginal answer: the two series are apart, on their own sides of zero.
  expect_gt(mean(p$posterior_predict[, 4]) - mean(p$posterior_predict[, 1]), 4)

  expect_error(quiet(et_predict(m, transform(.ahead, t = 40))), "unique")
  expect_error(quiet(et_predict(m, .ahead[c("g", "x")])), "needs the column")
})

test_that("a count series with ar(cov = TRUE) starts from its last level", {
  skip_on_cran()
  skip_if_not_installed("brms")
  d <- .two_series(count = TRUE)
  m <- quiet(et_fit(y ~ x + ar(t, g, cov = TRUE), data = d, chains = 1, iter = 1500,
                    seed = 1, family = stats::poisson()))
  p <- quiet(et_predict(m, .ahead, seed = 1))$posterior_predict
  expect_true(all(p >= 0 & p == round(p)))
  # err is numbered in the order of fit$data; its last value per series, carried one
  # step, gives the median rate.
  b    <- as.matrix(m$fit)
  own  <- m$fit$data
  rate <- vapply(c("b", "a"), function(g) {
    e <- b[, sprintf("err[%d]", which(own$g == g & own$t == 40))]
    stats::median(exp(b[, "b_Intercept"] + b[, "ar[1]"] * e))
  }, numeric(1))
  expect_equal(unname(apply(p[, c(1, 4)], 2, stats::median)), unname(rate),
               tolerance = 0.35)
  # Around the mean level, exp(1.5) = 4.5, both medians would be about that.
  expect_gt(stats::median(p[, 4]), 2 * exp(1.5))
  expect_lt(stats::median(p[, 1]), exp(1.5))
})
