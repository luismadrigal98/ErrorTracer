# Driver uncertainty must leave every other term of the model where it is.
#
# Up to 1.4.3, env_noise, env_ensemble and et_sobol() rebuilt the mean from the
# intercept and the coefficients named after a column, so group effects, smooths,
# offsets and me() terms dropped out of the forecast without a message.

quiet <- function(expr) suppressMessages(suppressWarnings(expr))
stub  <- function(formula) list(formula = formula)     # all .driver_route() reads
route <- function(formula, uncertain, newdata, draw_names = character(), ...) {
  fit <- stub(formula)
  .driver_route(fit, newdata, uncertain, .model_drivers(fit, newdata),
                draw_names, ...)
}
.nd <- data.frame(y = 0, x = 1:3 / 2, z = c(-1, 0, 1), w = 1, s = 0.1, n = 1:3,
                  g = factor(c("a", "b", "c")))

# ── Reading the formula ─────────────────────────────────────────────────────

test_that("the default drivers are the numeric predictors, in formula order", {
  default <- function(f) .model_drivers(stub(f), .nd)$default
  expect_equal(default(brms::bf(y ~ z + x)), c("z", "x"))
  expect_equal(default(brms::bf(y ~ x * z + g + (1 | n))), c("x", "z"))
  expect_equal(default(brms::bf(y ~ s(x) + (1 + z | g))), c("x", "z"))
  # Known by construction, or carrying their own error: only when named.
  expect_equal(default(brms::bf(y ~ x + offset(w) + me(z, s))), "x")
  expect_equal(default(brms::bf(y ~ x, sigma ~ z)), "x")
  expect_equal(default(brms::bf(y ~ a * x, a ~ z, nl = TRUE)), c("x", "z"))
})

test_that("only a driver that enters once, as itself, takes the linear route", {
  b <- c("b_x", "b_z")
  expect_equal(route(brms::bf(y ~ x + z + (1 | g)), "x", .nd, b), c(x = "b_x"))
  for (f in list(y ~ x * z, y ~ x + I(x^2), y ~ x + s(x), y ~ x + (x | g),
                 y ~ log(x), y ~ z + offset(x))) {
    expect_true(is.na(route(brms::bf(f), "x", .nd, b)), label = deparse(f))
  }
  # z is plain in the first two of these although x is not.
  expect_equal(route(brms::bf(y ~ x + I(x^2) + z), "z", .nd, b), c(z = "b_z"))
})

test_that("a lone me() term uses its own coefficient", {
  expect_equal(route(brms::bf(y ~ x + me(z, s)), "z", .nd, c("b_x", "bsp_mezs")),
               c(z = "bsp_mezs"))
})

test_that("a driver that cannot be propagated stops with the term's name", {
  b <- c("b_x", "b_z")
  expect_error(route(brms::bf(y ~ x, sigma ~ x), "x", .nd, b), "sigma")
  expect_error(route(brms::bf(y ~ x + gp(z)), "z", .nd, b), "gp\\(z\\)")
  expect_error(route(brms::bf(y ~ x:me(z, s)), "z", .nd, b), "me\\(z, s\\)")
  expect_error(route(brms::bf(y ~ x * w + me(z, s)), "x", .nd, b), "latent")
  expect_error(route(brms::bf(y ~ g), "g", .nd, b), "not numeric")
  expect_error(route(brms::bf(y ~ x + (x | g)), "x", .nd, b, new_levels = TRUE),
               "varies by group")
})

# ── Fitted models ───────────────────────────────────────────────────────────

test_that("driver noise and ensembles keep group effects, smooths and offsets", {
  skip_on_cran()
  skip_if_not_installed("brms")
  set.seed(1)
  n <- 240
  d <- data.frame(a = rnorm(n), x = rnorm(n), z = rnorm(n), v = runif(n, -2, 2),
                  g = factor(rep(c("a", "b", "c"), n / 3)))
  d$w <- 3 * d$z
  d$y <- d$a + d$x + 1.5 * d$x * d$z + 3 * sin(d$v) + d$w +
    c(a = -5, b = 0, c = 5)[as.character(d$g)] + rnorm(n, 0, 0.5)
  fit <- quiet(brms::brm(y ~ a + x * z + s(v) + offset(w) + (1 | g), d, chains = 1,
                         iter = 1500, seed = 1, refresh = 0, silent = 2))
  m   <- quiet(as_et_model(fit, data = d))
  new <- data.frame(a = 0, x = 0, z = c(-1, 0, 1), v = c(-1.5, 0, 1.5),
                    g = factor(c("a", "b", "c")), w = c(-3, 0, 3))

  p0   <- quiet(et_predict(m, new, seed = 1))
  mean0 <- colMeans(p0$posterior_linpred)
  expect_gt(diff(range(mean0)), 12)                     # the terms matter
  b    <- as.matrix(fit)
  same_mean <- function(p) {
    expect_lt(max(abs(colMeans(p$predictive_draws) - mean0)), 0.25)
  }

  # A plain column: shift = noise times its coefficient.
  p <- quiet(et_predict(m, new, env_noise = list(a = 0.5), seed = 1))
  same_mean(p)
  expect_equal(p$decomposition$env_var, rep(mean(b[, "b_a"]^2) * 0.25, 3),
               tolerance = 0.3)

  # A column that is also in an interaction: slope b_x + b_x:z * z.
  p <- quiet(et_predict(m, new, env_noise = list(x = 0.5), seed = 1))
  same_mean(p)
  slope2 <- colMeans((b[, "b_x"] + outer(b[, "b_x:z"], new$z))^2)
  expect_equal(apply(p$lp_perturbed - p$posterior_linpred, 2, var), slope2 * 0.25,
               tolerance = 0.15)

  # The two routes agree, value for value, where both apply.
  drivers <- .model_drivers(fit, new)
  draws   <- .brms_draws_matrix(fit)
  linear  <- .driver_shift(fit, new, "a", drivers, draws)
  forced  <- .driver_shift(fit, new, c("a", "x"), drivers, draws)
  ids     <- c(5L, 2L, 2L, 700L)                        # unsorted, repeated
  moved   <- list(a = matrix(rnorm(12), 4, 3))
  expect_equal(forced(ids, moved), linear(ids, moved), tolerance = 1e-6)

  # A new group: the group effect cancels out of the shift.
  strange <- transform(new, g = "new")
  p <- quiet(et_predict(m, strange, env_noise = list(x = 0.5), seed = 1))
  expect_equal(apply(p$lp_perturbed - p$posterior_linpred, 2, var), slope2 * 0.25,
               tolerance = 0.15)

  ens <- list(a = matrix(rnorm(600, 0, 0.5), 200, 3))
  p   <- quiet(et_predict(m, new, env_ensemble = ens, seed = 1))
  same_mean(p)
  expect_equal(p$decomposition$env_var, rep(mean(b[, "b_a"]^2) * 0.25, 3),
               tolerance = 0.35)
})

test_that("et_sobol() keeps group effects and counts binomial trials", {
  skip_on_cran()
  skip_if_not_installed("brms")
  set.seed(1)
  n <- 300
  d <- data.frame(x = rnorm(n), g = factor(rep(c("a", "b", "c"), n / 3)), size = 20)
  p <- plogis(0.8 * d$x + c(a = -2, b = 0, c = 1)[as.character(d$g)])
  d$y <- rbinom(n, 20, p)
  fit <- quiet(brms::brm(y | trials(size) ~ x + (1 | g), d,
                         family = stats::binomial(), chains = 1, iter = 1500,
                         seed = 1, refresh = 0, silent = 2))
  new <- data.frame(x = 0, g = factor(c("a", "b", "c")), size = 20)
  m   <- quiet(as_et_model(fit, data = d))
  p0  <- quiet(et_predict(m, new, seed = 1))
  p1  <- quiet(et_predict(m, new, env_noise = list(x = 0.5), seed = 1))
  expect_equal(colMeans(p1$predictive_draws), colMeans(p0$predictive_draws),
               tolerance = 0.1)

  s     <- quiet(et_sobol(p1, n_sobol = 8192, seed = 1))
  slope <- as.matrix(fit)[, "b_x"]
  noise <- stats::qnorm(stats::ppoints(400), 0, 0.5)
  exact <- vapply(1:3, function(i) {
    mu <- 20 * stats::plogis(p0$posterior_linpred[, i] + outer(slope, noise))
    c(var(as.vector(mu)), var(colMeans(mu)) / var(as.vector(mu)))
  }, numeric(2))
  expect_equal(s$var_mu, exact[1, ], tolerance = 0.1)
  expect_equal(s$S_env, exact[2, ], tolerance = 0.1)
  expect_equal(s$residual_var, p0$decomposition$residual_var, tolerance = 0.01)
})

test_that("et_sobol() uses env_cov and env_dist", {
  skip_on_cran()
  skip_if_not_installed("brms")
  set.seed(1)
  n   <- 300
  d   <- data.frame(x1 = rgamma(n, 4, 2), x2 = rgamma(n, 4, 2))
  d$y <- rpois(n, exp(0.2 + 0.4 * d$x1 + 0.3 * d$x2))
  fit <- quiet(brms::brm(y ~ x1 + x2, d, family = stats::poisson(), chains = 1,
                         iter = 1500, seed = 1, refresh = 0, silent = 2))
  m   <- quiet(as_et_model(fit, data = d))
  new <- data.frame(x1 = c(1, 2), x2 = c(2, 1))
  sds <- c(x1 = 0.8, x2 = 0.5)
  R   <- matrix(c(1, -0.8, -0.8, 1), 2, dimnames = list(names(sds), names(sds)))
  b   <- as.matrix(fit)[, c("b_Intercept", "b_x1", "b_x2")]

  # Large direct simulation, sharing no code with the package: variance of the mean,
  # and the part of it that the drivers explain on their own.
  truth <- function(i, rho, gamma) {
    set.seed(10 + i)
    z  <- matrix(rnorm(8e5), ncol = 2)
    z[, 2] <- rho * z[, 1] + sqrt(1 - rho^2) * z[, 2]
    x  <- vapply(1:2, function(j) {
      at <- new[i, j]
      if (!gamma) return(at + sds[[j]] * z[, j])
      qgamma(pnorm(z[, j]), shape = (at / sds[[j]])^2, rate = at / sds[[j]]^2)
    }, numeric(4e5))
    s  <- sample.int(nrow(b), 4e5, replace = TRUE)
    mu <- exp(b[s, 1] + b[s, 2] * x[, 1] + b[s, 3] * x[, 2])
    ids  <- seq(1, nrow(b), length.out = 100)
    mean_over_draws <- rowMeans(vapply(ids, function(k) {
      exp(b[k, 1] + b[k, 2] * x[, 1] + b[k, 3] * x[, 2])
    }, numeric(4e5)))
    c(var(mu), var(mean_over_draws) / var(mu))
  }

  sobol <- function(...) {
    p <- quiet(et_predict(m, new, env_noise = as.list(sds), seed = 1, ...))
    quiet(et_sobol(p, n_sobol = 65536, seed = 1))
  }
  check <- function(s, rho, gamma) {
    exact <- vapply(1:2, truth, numeric(2), rho = rho, gamma = gamma)
    expect_equal(s$var_mu, exact[1, ], tolerance = 0.06)
    expect_equal(s$S_env, exact[2, ], tolerance = 0.06)
    exact[1, ]
  }
  none <- check(sobol(), 0, FALSE)
  cor  <- check(sobol(env_cov = R), -0.8, FALSE)
  dist <- check(sobol(env_dist = "gamma"), 0, TRUE)
  both <- check(sobol(env_cov = R, env_dist = "gamma"), -0.8, TRUE)
  # The cases differ by more than the tolerance, so ignoring either setting fails.
  expect_true(all(abs(cor / none - 1) > 0.2))
  expect_true(all(abs(dist / none - 1) > 0.1))
  expect_true(all(abs(both / cor - 1) > 0.1))

  ens <- list(x1 = matrix(rnorm(40, 1.5, 0.2), 20))
  p   <- quiet(et_predict(m, new, env_noise = as.list(sds), env_ensemble = ens,
                          seed = 1))
  expect_error(et_sobol(p), "cannot use an env_ensemble")
})

test_that("noise combines with et_fit(eiv =), on either predictor", {
  skip_on_cran()
  skip_if_not_installed("brms")
  set.seed(1)
  n <- 200
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n))
  d$y <- d$x1 + 3 * d$x2 + rnorm(n, 0, 0.5)
  m   <- quiet(et_fit(y ~ x1 + x2, data = d, eiv = list(x2 = 0.1), chains = 1,
                      iter = 1200, seed = 1))
  new <- data.frame(x1 = 0, x2 = c(-1, 0, 1))
  mean0 <- colMeans(quiet(et_predict(m, new, seed = 1))$posterior_linpred)
  for (noise in list(list(x1 = 0.5), list(x2 = 0.5))) {
    said <- utils::capture.output(type = "message", {
      p <- withCallingHandlers(
        et_predict(m, new, env_noise = noise, seed = 1),
        warning = function(w) {
          message(conditionMessage(w))
          invokeRestart("muffleWarning")
        })
    })
    expect_lt(max(abs(colMeans(p$predictive_draws) - mean0)), 0.3)
    exact <- if (names(noise) == "x1") 0.25 else 2.25
    expect_equal(p$decomposition$env_var, rep(exact, 3), tolerance = 0.35)
    expect_equal(any(grepl("double-count", said)), names(noise) == "x2")
  }
})

test_that("a modeled sigma reaches the budget and the redrawn predictions", {
  skip_on_cran()
  skip_if_not_installed("brms")
  set.seed(1)
  n <- 300
  d <- data.frame(x = rnorm(n), z = rnorm(n))
  d$y <- d$x + rnorm(n, 0, exp(0.2 + 0.6 * d$z))
  fit <- quiet(brms::brm(brms::bf(y ~ x, sigma ~ z), d, chains = 1, iter = 1500,
                         seed = 1, refresh = 0, silent = 2))
  m   <- quiet(as_et_model(fit, data = d))
  new <- data.frame(x = 0, z = c(-1, 0, 1))
  b   <- as.matrix(fit)
  exact <- colMeans(exp(b[, "b_sigma_Intercept"] + outer(b[, "b_sigma_z"], new$z))^2)
  p   <- quiet(et_predict(m, new, env_noise = list(x = 0.5), n_perturb = 700,
                          seed = 1))
  expect_equal(p$decomposition$residual_var, exact, tolerance = 0.02)
  expect_false(anyNA(p$decomposition$closure_gap))
  expect_error(quiet(et_predict(m, new, env_noise = list(z = 0.5))), "sigma")
})

# ── Dispersion as a matrix ──────────────────────────────────────────────────

test_that("a dispersion per draw and row gives the family variance per row", {
  mu    <- matrix(4, 5000, 2)
  by    <- function(a, b) cbind(rep(a, 5000), rep(b, 5000))
  check <- function(family, disp, exact) {
    f <- list(family = family, link = "identity")
    expect_equal(.family_residual_var(f, mu, disp), exact)
    set.seed(1)
    expect_equal(apply(.family_rng(f, mu, disp), 2, var), exact, tolerance = 0.12)
  }
  check("gaussian", list(sigma = by(1, 3)), c(1, 9))
  check("student", list(sigma = by(1, 3), nu = rep(10, 5000)), c(1, 9) * 10 / 8)
  check("negbinomial", list(shape = by(2, 8)), 4 + 16 / c(2, 8))
  check("gamma", list(shape = by(2, 8)), 16 / c(2, 8))
})
