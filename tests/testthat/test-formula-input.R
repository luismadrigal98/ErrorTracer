# et_fit() reads and rewrites its formula, so it has to know what it was given.

test_that("text and a plain bf() are the formula they hold", {
  for (f in list("y ~ x", y ~ x, brms::bf(y ~ x), brms::bf("y ~ x"))) {
    expect_equal(deparse(.plain_formula(f, globalenv())), "y ~ x")
  }
})

test_that("a bf() that holds more is refused, not silently reduced", {
  for (f in list(brms::bf(y ~ x, sigma ~ z), brms::bf(y ~ x, sigma = 1),
                 brms::bf(y ~ x, center = FALSE), brms::bf(y ~ x, decomp = "QR"),
                 brms::bf(y ~ a * x, a ~ 1, nl = TRUE),
                 brms::bf(y ~ x, family = stats::poisson()))) {
    expect_error(et_fit(f, data = data.frame(y = 1, x = 1)), "as_et_model")
  }
  expect_error(et_fit(3, data = data.frame(y = 1)), "must be a formula")
})
