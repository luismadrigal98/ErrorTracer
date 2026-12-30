# ******************************************************************************
# Forecasts from an autocorrelation term in covariance form
# ______________________________________________________________________________
# With ar(cov = TRUE), ma(cov = TRUE), arma(cov = TRUE) and cosy(), brms describes
# the residuals of a series by their covariance matrix, and for new rows it draws
# them from the marginal distribution: zero mean, stationary variance, whatever was
# last observed. That is a prediction for a new series, not a forecast of this one.
# (With cov = FALSE brms does carry the last residual forward.)
#
# Here the residuals of the forecast rows are drawn given those of the training
# rows of the same group, jointly over all leads. In units of sigma both are
# normal with the correlation matrix of the process, so for training rows 1 and
# forecast rows 2 the conditional distribution has
#
#   mean        R21 R11^-1 z1
#   covariance  R22 - R21 R11^-1 R12.
#
# For a student family brms gives each group one multivariate t. The conditional is
# then again a t, with nu + n1 degrees of freedom and the covariance multiplied by
# (nu + z1' R11^-1 z1) / (nu + n1).
#
# Gaussian and student residuals are observed (y - mu). Other families have a latent
# residual per training row, err[n], on the scale of the linear predictor, which brms
# stores with the fit.

# The covariance-form term of a fit: its kind ("arma" or "cosy"), time and group.
# NULL when there is none, which includes sar(), car(), fcor() and cov = FALSE. Stops
# for the ones that cannot be conditioned.
.cov_term <- function(fit) {
  ac <- tryCatch(brms::brmsterms(fit$formula)$dpars$mu$ac,
                 error = function(e) NULL)
  if (is.null(ac)) return(NULL)
  constructors <- c("ar", "ma", "arma", "cosy", "unstr", "sar", "car", "fcor")
  env <- new.env(parent = environment(ac) %||% globalenv())
  for (f in constructors) assign(f, getExportedValue("brms", f), envir = env)
  labels <- attr(stats::terms(ac), "term.labels")
  terms  <- lapply(labels, function(l) eval(str2lang(l), envir = env))
  called <- vapply(labels, function(l) as.character(str2lang(l)[[1L]]),
                   character(1))
  is_cov <- called %in% c("cosy", "unstr") |
    (called %in% c("ar", "ma", "arma") &
       vapply(terms, function(t) isTRUE(t$cov), logical(1)))
  if (!any(is_cov)) return(NULL)
  if (length(terms) > 1L) {
    stop("Forecasts are not available for a model that combines ",
         labels[is_cov][1L], " with another autocorrelation term.",
         call. = FALSE)
  }
  given <- function(x) if (is.null(x) || is.na(x) || x == "NA") NULL else x
  list(kind  = if (called %in% c("cosy", "unstr")) called else "arma",
       label = labels, time = given(terms[[1L]]$time),
       group = given(terms[[1L]]$gr))
}

# Place of every row in its series, as a whole number of steps. Training rows come in
# the order of fit$data, which is the one brms numbers its residuals in. Steps that
# only the forecast skips are counted; a fit that counted rows across gaps in training
# forecasts by row too (see .forecast_series()).
.series_positions <- function(fit, term, newdata, time_gaps) {
  need    <- c(term$time, all.vars(str2lang(term$group %||% "1")))
  missing <- setdiff(need, names(newdata))
  if (length(missing)) {
    stop("newdata needs the column(s) ", paste(missing, collapse = ", "),
         " of the autocorrelation term ", term$label, ".", call. = FALSE)
  }
  group_of <- function(d) {
    if (is.null(term$group)) return(rep("1", nrow(d)))
    do.call(paste, c(lapply(all.vars(str2lang(term$group)),
                            function(v) as.character(d[[v]])), sep = "_"))
  }
  n1    <- nrow(fit$data)
  group <- c(group_of(fit$data), group_of(newdata))
  n     <- length(group)
  if (is.null(term$time)) {
    place <- stats::ave(seq_len(n), group, FUN = seq_along)
  } else {
    response <- all.vars(brms::brmsterms(fit$formula)$respform)
    column <- function(d, g) {
      out <- data.frame(g, stringsAsFactors = FALSE)
      names(out) <- term$group %||% ".series"
      out[[term$time]] <- d[[term$time]]
      # The rows .forecast_series() adds for skipped steps carry the response.
      for (r in response) out[[r]] <- rep(NA, nrow(out))
      out
    }
    series <- .forecast_series(fit, column(fit$data, group[seq_len(n1)]),
                               column(newdata, group[-seq_len(n1)]), time_gaps)
    # The absent steps, if any, come after the rows asked for.
    at     <- series$data[[term$time]]
    g_all  <- as.character(series$data[[1L]])
    if (anyNA(at)) {
      stop("'", term$time, "' is missing in some rows.", call. = FALSE)
    }
    if (anyDuplicated(data.frame(g_all, at))) {
      stop("Time points within a series must be unique: '", term$time,
           "' repeats, or a forecast is at a time seen in training.",
           call. = FALSE)
    }
    place <- integer(length(at))
    for (rows in split(seq_along(at), g_all)) {
      place[rows[order(at[rows])]] <- seq_along(rows)
    }
    place <- place[seq_len(n)]
  }
  list(train = data.frame(group = group[seq_len(n1)], at = place[seq_len(n1)]),
       new   = data.frame(group = group[-seq_len(n1)], at = place[-seq_len(n1)]))
}

# Correlation at a matrix of lags, scaled as brms scales it: sigma is the SD of an
# innovation for ar/ma/arma, and of the residual itself for cosy.
.lag_correlation <- function(kind, ar = NULL, ma = NULL, cosy = NULL) {
  if (kind == "cosy") return(function(lag) ifelse(lag == 0, 1, cosy))
  ar <- ar %||% 0
  ma <- ma %||% 0
  at_zero  <- (1 + ma^2 + 2 * ar * ma) / (1 - ar^2)
  at_first <- (1 + ar * ma) * (ar + ma) / (1 - ar^2)
  function(lag) ifelse(lag == 0, at_zero, at_first * ar^pmax(lag - 1, 0))
}

# Residuals of the forecast rows, in units of sigma, given those of the training rows.
# z: [draws x training rows]; correlation: one function of lag per draw; nu: degrees of
# freedom per draw, or NULL for a normal. Returns [draws x forecast rows].
.conditional_residuals <- function(z, train_at, new_at, correlation, nu = NULL) {
  n1   <- length(train_at)
  n2   <- length(new_at)
  lags <- abs(outer(c(train_at, new_at), c(train_at, new_at), "-"))
  old  <- seq_len(n1)
  out  <- matrix(NA_real_, length(correlation), n2)
  for (s in seq_along(correlation)) {
    R     <- matrix(correlation[[s]](lags), n1 + n2)
    mean  <- numeric(n2)
    cov   <- R[n1 + seq_len(n2), n1 + seq_len(n2), drop = FALSE]
    scale <- 1
    df    <- if (!is.null(nu)) nu[s]
    if (n1) {
      U    <- chol(R[old, old, drop = FALSE])
      half <- backsolve(U, R[old, n1 + seq_len(n2), drop = FALSE],
                        transpose = TRUE)
      a    <- backsolve(U, z[s, ], transpose = TRUE)
      mean <- as.numeric(crossprod(half, a))
      cov  <- cov - crossprod(half)
      if (!is.null(nu)) {
        scale <- (df + sum(a^2)) / (df + n1)
        df    <- df + n1
      }
    }
    e <- as.numeric(stats::rnorm(n2) %*% chol(cov))
    if (!is.null(nu)) e <- e * sqrt(scale * df / stats::rchisq(1L, df))
    out[s, ] <- mean + e
  }
  out
}

# Posterior predictive draws for the rows of newdata, continuing each series from its
# training rows. lp is the linear predictor without the autocorrelation, and draw s
# of everything belongs to draw s of the fit. Returns the draws and, for a family with
# latent residuals, those residuals: the rate of a count is inv_link(lp + latent), and
# the budget and the driver uncertainty have to be evaluated there too.
.posterior_predict_cov <- function(fit, term, newdata, draw_ids, lp,
                                   time_gaps = "fill", level_args = list(),
                                   trials = NULL) {
  family  <- fit$family
  natural <- .family_has_natural_residuals(family)
  refuse  <- function(...) {
    stop("Cannot forecast from ", term$label, " in this model: ", ...,
         call. = FALSE)
  }
  adds <- names(brms::brmsterms(fit$formula)$adforms)
  if (length(setdiff(adds, "trials"))) {
    refuse("the response has the addition ", setdiff(adds, "trials")[1L], "().")
  }
  where <- .series_positions(fit, term, newdata, time_gaps)
  if (term$kind == "unstr") {
    if (!any(where$new$group %in% where$train$group)) {
      pp <- do.call(brms::posterior_predict,
                    c(list(fit, newdata = newdata, draw_ids = draw_ids),
                      level_args))
      return(list(draws = pp, latent = NULL))
    }
    refuse("brms would ignore the observations of the same series, and an ",
           "unstructured correlation says nothing about new times. Use ar(), ",
           "arma() or cosy().")
  }

  draws <- .brms_draws_matrix(fit)[draw_ids, , drop = FALSE]
  if (natural) {
    if (any(grepl("\\b(me|mi)\\(", .model_terms(fit)$label))) {
      refuse("its residuals depend on latent predictors, which brms draws ",
             "afresh in every call.")
    }
    mean_of <- function(eta) .apply_inv_link(eta, family)
    sigma   <- function(d) {
      s <- .dispersion_draws(fit, d, draw_ids, draws, level_args)$sigma
      if (is.matrix(s)) s else matrix(s, length(draw_ids), nrow(d))
    }
    y  <- as.numeric(brms::get_y(fit, sort = TRUE))
    mu <- mean_of(brms::posterior_linpred(fit, newdata = fit$data,
                                          draw_ids = draw_ids,
                                          incl_autocor = FALSE))
    z  <- (matrix(y, nrow(mu), ncol(mu), byrow = TRUE) - mu) / sigma(fit$data)
    scale_new <- sigma(newdata)
  } else {
    columns <- paste0("err[", seq_len(nrow(fit$data)), "]")
    if (!all(c(columns, "sderr") %in% colnames(draws))) {
      refuse("its latent residuals were not stored with the fit.")
    }
    z         <- draws[, columns, drop = FALSE] / draws[, "sderr"]
    scale_new <- matrix(draws[, "sderr"], length(draw_ids), nrow(newdata))
  }
  nu <- NULL
  if (tolower(family$family) == "student") {
    nu <- .dispersion_draws(fit, newdata, draw_ids, draws, level_args)$nu
    if (is.null(nu) || is.matrix(nu)) {
      refuse("nu has a formula of its own.")
    }
  }

  value <- function(name, s) if (name %in% colnames(draws)) draws[[s, name]]
  correlation <- lapply(seq_along(draw_ids), function(s) {
    .lag_correlation(term$kind, ar = value("ar[1]", s), ma = value("ma[1]", s),
                     cosy = value("cosy", s))
  })
  e <- matrix(NA_real_, length(draw_ids), nrow(newdata))
  for (g in unique(where$new$group)) {
    old  <- which(where$train$group == g)
    rows <- which(where$new$group == g)
    e[, rows] <- .conditional_residuals(z[, old, drop = FALSE],
                                        where$train$at[old], where$new$at[rows],
                                        correlation, nu)
  }
  e <- e * scale_new

  if (natural) return(list(draws = mean_of(lp) + e, latent = NULL))
  mu <- .apply_trials(.apply_inv_link(lp + e, family), trials)
  pp <- .family_rng(family, mu,
                    .dispersion_draws(fit, newdata, draw_ids, draws, level_args),
                    trials)
  if (is.null(pp)) {
    refuse("no response-distribution sampler is defined for family '",
           family$family, "'.")
  }
  list(draws = pp, latent = e)
}
