# ******************************************************************************
# Time steps of an autocorrelated series
# ______________________________________________________________________________
# brms uses the time variable of ar() / ma() / arma() only to ORDER the rows. The
# lag then runs from one row to the next, so a gap of nine years counts as one
# step: in the likelihood, and again when the process is carried into the
# forecast. With gaps in training the coefficient is biased toward zero and sigma
# upward; with gaps in the forecast the intervals are too narrow.
#
# The functions here put an unevenly sampled series back on its own time grid by
# adding each absent step as a row with a missing response. In the fit those
# responses are parameters (brms's `y | mi()`), which gives the exact likelihood
# of the observed rows: with an identity link and one sigma, the residual of an
# absent step is drawn around phi * (previous residual) whatever its predictors
# are. In the forecast brms simulates them on the way to the next row.
#
# A series without gaps never reaches brms any differently than before.

# The ar() / ma() / arma() term of a formula, when it is the only one and names a
# time variable; NULL otherwise. brms's own constructors read the term.
.series_term <- function(formula) {
  if (inherits(formula, "brmsfit")) formula <- formula$formula
  tryCatch({
    bt     <- brms::brmsterms(formula)
    labels <- attr(stats::terms(bt$dpars$mu$ac), "term.labels")
    if (length(labels) != 1L) return(NULL)
    env  <- list2env(list(ar = brms::ar, ma = brms::ma, arma = brms::arma),
                     parent = baseenv())
    term <- eval(str2lang(labels), envir = env)
    if (is.na(term$time) || term$time == "NA") return(NULL)
    mu     <- bt$dpars$mu
    fixed  <- as.list(attr(stats::terms(mu$fe), "variables"))[-1L]
    simple <- vapply(fixed, is.name, logical(1))
    list(
      time     = term$time,
      group    = if (is.na(term$gr) || term$gr == "NA") NULL else term$gr,
      p        = as.integer(term$p),
      q        = as.integer(term$q),
      cov      = isTRUE(term$cov),
      response = all.vars(bt$respform),
      # Everything else the formula reads, and the predictors that enter it as
      # they are: x, but not the x of factor(x), log(x), s(x) or mo(x).
      vars     = all.vars(bt$allvars),
      bare     = setdiff(
        vapply(fixed[simple], as.character, character(1)),
        c(unlist(lapply(c(fixed[!simple], mu[c("sm", "sp", "gp", "cs")]),
                        all.vars)), mu$re$group)
      ),
      # Additions to the response (se(), weights(), mi(), ...) and terms with
      # latent predictors, neither of which a copied row can stand in for.
      plain    = !length(bt$adforms) &&
        !any(grepl("^(me|mi)\\(", attr(stats::terms(mu$sp %||% ~1),
                                        "term.labels")))
    )
  }, error = function(e) NULL)
}

# Consecutive rows of each group, in time order: row numbers `from` and `to`, and
# the time between them. NULL when the time variable is not numeric or a date.
.series_gaps <- function(data, term) {
  time <- data[[term$time]]
  if (!is.numeric(time) && !inherits(time, c("Date", "POSIXct"))) return(NULL)
  time  <- as.numeric(time)
  group <- if (is.null(term$group)) rep("1", nrow(data)) else
    as.character(data[[term$group]])
  rows  <- order(group, time)
  from  <- rows[-length(rows)]
  to    <- rows[-1L]
  same  <- group[from] == group[to]
  data.frame(from = from[same], to = to[same],
             gap  = time[to[same]] - time[from[same]])
}

# Length of one time step, read off the gaps between observations. The smallest
# gaps are taken as one step, and every other gap has to be a whole number of
# steps within `tol` of a step; failing that, a half, a third and a quarter of
# the smallest gap are tried, because a series seen every 2 or 3 years runs in
# steps of one year. NULL when nothing fits, or when fewer than one step in five
# was observed: irregular dates always fit a daily grid, which would turn a
# handful of rows into a series of missing days with a coefficient per day.
#
# tol = 0.10 places days, weeks, months, quarters and years without error when up
# to 60% of them are missing, and gives none of them a wrong grid. Months need
# it: at 0.05 their 28 to 31 days no longer pass as one step.
.time_step <- function(gaps, tol = 0.10, min_seen = 0.20) {
  if (!length(gaps) || anyNA(gaps) || any(gaps <= 0)) return(NULL)
  smallest <- mean(gaps[gaps < 1.5 * min(gaps)])
  for (parts in 1:4) {
    step <- smallest / parts
    for (i in 1:10) {
      steps <- pmax(1, round(gaps / step))
      step  <- sum(gaps) / sum(steps)
    }
    if (all(abs(gaps / step - steps) <= tol)) {
      return(if (length(gaps) / sum(steps) >= min_seen) step else NULL)
    }
  }
  NULL
}

# Rows for the steps a series skips: copies of the row before each gap, at their
# own times and with a missing response. A data frame of no rows when nothing is
# skipped; NULL when a gap is not a whole number of steps.
.absent_steps <- function(data, term, step, tol = 0.10) {
  gaps  <- .series_gaps(data, term)
  steps <- round(gaps$gap / step)
  if (any(steps < 1) || any(abs(gaps$gap / step - steps) > tol)) return(NULL)
  n_absent <- steps - 1
  rows <- data[rep(gaps$from, n_absent), , drop = FALSE]
  rows[[term$time]] <- rows[[term$time]] +
    rep(gaps$gap / steps, n_absent) * sequence(n_absent)
  for (r in term$response) rows[[r]] <- rep(NA, nrow(rows))
  rows
}

# Rows that can carry a step: every variable present except, possibly, the
# response. brms drops the others, which leaves gaps of its own.
.series_rows <- function(data, term) {
  data <- as.data.frame(data)
  vars <- intersect(term$vars, names(data))
  data[stats::complete.cases(data[setdiff(vars, term$response)]), , drop = FALSE]
}

# Whether absent steps can be rows of the fit. They give the exact likelihood for
# a first-order process in the residuals of the response, and brms's mi() does not
# combine with cov = TRUE, other response additions or latent predictors.
.can_fill_steps <- function(term, family) {
  term$p == 1L && term$q == 0L && !term$cov && term$plain &&
    .family_has_natural_residuals(family) &&
    identical(family$link %||% "identity", "identity")
}

# The arguments for brms::brm() that also decide its data and default priors.
.design_args <- function(brm_args) {
  brm_args[names(brm_args) %in%
             c("family", "data2", "knots", "drop_unused_levels")]
}

# Whether the observed rows enter the model exactly as they would without the
# added ones. A predictor computed from all rows, such as scale(x), poly(x, 2) or
# s(x), changes with every row added, and the meaning of its prior with it.
.same_design <- function(formula, data, new_formula, new_data, brm_args) {
  design <- function(f, d) {
    suppressWarnings(do.call(brms::make_standata,
                             c(list(brms::bf(f), data = d),
                               .design_args(brm_args))))
  }
  at <- function(x, rows) if (is.matrix(x)) x[rows, , drop = FALSE] else x[rows]
  tryCatch({
    given  <- design(formula, data)
    filled <- design(new_formula, new_data)
    seen   <- setdiff(seq_len(filled$N), filled$Jmi)
    by_row <- names(given)[vapply(given, NROW, integer(1)) == given$N]
    all(vapply(setdiff(by_row, c("Y", "J_lag")), function(part) {
      isTRUE(all.equal(at(given[[part]], seq_len(given$N)),
                       at(filled[[part]], seen), check.attributes = FALSE))
    }, logical(1)))
  }, error = function(e) FALSE)
}

# What et_fit() hands to brms. The formula and the data come back untouched
# unless the series skips steps and those can be filled. `brm_args` are the
# caller's further arguments for brms::brm().
.training_series <- function(formula, data, time_gaps = "fill",
                             brm_args = list()) {
  as_given <- list(formula = formula, data = data, n_absent = 0L)
  term <- .series_term(formula)
  if (is.null(term) || time_gaps == "ignore") return(as_given)
  if (!all(c(term$time, term$group, term$response) %in% names(data))) {
    return(as_given)                                  # brms explains it better
  }

  rows <- .series_rows(data, term)
  if (is.null(.series_gaps(rows, term))) return(as_given)
  seen <- stats::complete.cases(rows[term$response])
  # Rows without a response before the first or after the last observation of a
  # group carry no information, and would move the start of the series.
  time  <- rows[[term$time]]
  group <- if (is.null(term$group)) rep(1L, nrow(rows)) else
    as.character(rows[[term$group]])
  inside <- rep(FALSE, nrow(rows))
  for (g in unique(group[seen])) {
    span <- range(time[seen & group == g])
    inside[group == g & time >= span[1L] & time <= span[2L]] <- TRUE
  }
  rows <- rows[inside, , drop = FALSE]
  seen <- seen[inside]

  gaps <- .series_gaps(rows, term)
  if (is.null(gaps) || !nrow(gaps) || anyNA(gaps$gap) || any(gaps$gap <= 0)) {
    return(as_given)
  }
  step <- .time_step(gaps$gap)
  if (is.null(step)) {
    .et_warn("The times in '", term$time, "' do not follow one regular step, ",
             "so the autocorrelation term counts rows: every gap is treated as ",
             "a single step, whatever its length. If the series does have a ",
             "regular step, pass a time variable that counts steps (1, 2, 3, ",
             "...), or add the absent steps as rows with a missing response.")
    return(as_given)
  }
  absent   <- .absent_steps(rows, term, step)
  n_absent <- nrow(absent) + sum(!seen)
  if (!n_absent) return(as_given)

  skipped <- paste0("'", term$time, "' skips ", n_absent, " of the ",
                    n_absent + sum(seen), " steps in training")
  by_row  <- function(...) {
    .et_warn(skipped, ", and the autocorrelation term counts rows: each gap is ",
             "treated as a single step, which pulls the coefficient toward ",
             "zero and inflates sigma. ", ...)
    as_given
  }
  if (!.can_fill_steps(term, .family_argument(brm_args$family))) {
    return(by_row("The absent steps can only be filled for ar(p = 1) with ",
                  "cov = FALSE, a gaussian or student family with identity ",
                  "link, and a plain response without measurement-error ",
                  "predictors."))
  }

  # Predictors of an added step have no effect on the likelihood. Holding them at
  # the observed means keeps brms's centering, and with it the meaning of the
  # intercept prior, as it is without the added rows. Factors and transformed
  # predictors keep the values of the row before, which are valid ones.
  for (v in setdiff(term$bare, c(term$time, term$group, term$response))) {
    if (is.numeric(rows[[v]]) && is.null(dim(rows[[v]]))) {
      absent[[v]] <- rep(mean(rows[[v]][seen]), nrow(absent))
    }
  }
  filled <- list(formula = formula, data = rbind(rows, absent),
                 n_absent = n_absent)
  filled$formula[[2L]] <- call("|", formula[[2L]], quote(mi()))
  if (!.same_design(formula, data, filled$formula, filled$data, brm_args)) {
    return(by_row("The absent steps cannot be filled, because the formula has a ",
                  "predictor that is computed from all rows, such as scale(x), ",
                  "poly(x, 2) or s(x), and would change with the added ones. ",
                  "Compute it as a column of `data` instead, where possible."))
  }
  .et_info(skipped, ". They are added as steps with a missing response, so that ",
           "the autocorrelation spans the time between observations. Use ",
           "time_gaps = \"ignore\" to count rows instead.")
  filled
}

# The priors brms would give the series as supplied, for a fit with added steps.
# brms centers and scales its default priors on the response, and with a missing
# value in it falls back to a location of 0 and a scale of 2.5 without a word:
# harmless for a response near zero, ruinous for one in the hundreds. The defaults
# of the unfilled model are therefore written out; a prior the caller set stays.
.priors_as_unfilled <- function(prior, formula, data, brm_args = list()) {
  defaults <- suppressWarnings(do.call(
    brms::get_prior,
    c(list(brms::bf(formula), data = data), .design_args(brm_args))
  ))
  defaults <- defaults[nzchar(defaults$prior), , drop = FALSE]
  if (is.null(prior)) return(defaults)
  slot  <- function(p) paste(p$class, p$coef, p$group, p$resp, p$dpar, p$nlpar)
  extra <- defaults[!slot(defaults) %in% slot(prior), , drop = FALSE]
  if (nrow(extra)) c(prior, extra) else prior
}

# The series brms predicts on: the training rows followed by the forecast rows, plus
# a row for each step skipped between the end of training and the forecasts, or
# between one forecast and the next, so that the process runs over every step. The
# step comes from training. `forecast` holds the positions of the forecast rows.
.forecast_series <- function(fit, training_data, forecast_rows,
                             time_gaps = "fill") {
  joined <- function(training) list(
    data     = rbind(training, forecast_rows),
    forecast = nrow(training) + seq_len(nrow(forecast_rows))
  )
  by_row <- joined(training_data)
  term   <- .series_term(fit)
  if (is.null(term) || time_gaps == "ignore" ||
      !all(term$group %in% names(training_data))) return(by_row)

  training <- .series_rows(training_data, term)
  gaps     <- .series_gaps(training, term)
  if (is.null(gaps) || !nrow(gaps)) return(by_row)
  step <- .time_step(gaps$gap)
  if (is.null(step)) {
    .et_warn("The training times in '", term$time, "' do not follow one ",
             "regular step, so forecast rows are counted as consecutive steps ",
             "whatever the time between them.")
    return(by_row)
  }

  # A fit that counted rows has a coefficient and a sigma per row. Carried over
  # the time between forecasts they fit neither scale (sigma is inflated by the
  # training gaps, and would then accumulate over every step), so such a fit
  # forecasts by row, as it always did.
  if (any(round(.series_gaps(fit$data, term)$gap / step) > 1)) {
    .et_warn("'", term$time, "' skips steps in training and the fit counted ",
             "rows instead, so its forecast counts rows too.",
             if (.can_fill_steps(term, fit$family))
               " Refit with et_fit(time_gaps = \"fill\") to count time.")
    return(by_row)
  }

  series <- joined(training)
  gaps   <- .series_gaps(series$data, term)$gap
  if (any(gaps == 0, na.rm = TRUE)) return(by_row)    # brms explains it better
  absent <- if (!anyNA(gaps)) .absent_steps(series$data, term, step)
  if (is.null(absent)) {
    .et_warn("The forecast times in '", term$time, "' are ",
             if (anyNA(gaps)) "partly missing"
             else paste0("not a whole number of training steps apart (one step ",
                         "is ", signif(step, 4), ")"),
             ", so forecast rows are counted as consecutive steps whatever the ",
             "time between them.")
    return(by_row)
  }
  if (!nrow(absent)) return(by_row)
  series$data <- rbind(series$data, absent)
  series
}

# Pointwise log-likelihood of the observed rows of a fit with absent steps, or
# NULL when it is not available in closed form. brms::log_lik() cannot supply it:
# it is NA at the absent steps, and after each of them it depends on a freshly
# simulated value. For a Gaussian AR(1) the residual k steps after the last one
# observed is normal with mean phi^k times that residual and variance
# sigma^2 (1 + phi^2 + ... + phi^(2(k - 1))); at k = 1 this is what brms uses.
.log_lik_over_gaps <- function(fit) {
  term <- .series_term(fit)
  if (is.null(term) || term$p != 1L || term$q != 0L || term$cov ||
      !.is_gaussian_identity(fit$family)) {
    return(NULL)
  }
  # In the order of fit$data, which brms sorts by group and time; by default
  # get_y() returns the order in which the rows were supplied.
  y    <- as.numeric(brms::get_y(fit, sort = TRUE))
  mu   <- brms::posterior_linpred(fit, newdata = fit$data, incl_autocor = FALSE)
  gaps <- .series_gaps(fit$data, term)                # one row per step
  seen <- which(!is.na(y))
  draws <- as.matrix(fit, variable = c("ar[1]", "sigma"))
  phi   <- draws[, "ar[1]"]
  sigma <- draws[, "sigma"]

  # Steps back to the last observed row of the same group; 0 for a first row.
  back     <- integer(length(y))
  previous <- integer(length(y))
  for (i in seq_len(nrow(gaps))) {
    from <- gaps$from[i]
    to   <- gaps$to[i]
    if (is.na(y[from])) {
      back[to]     <- if (previous[from]) back[from] + 1L else 0L
      previous[to] <- previous[from]
    } else {
      back[to]     <- 1L
      previous[to] <- from
    }
  }
  vapply(seen, function(i) {
    residual <- y[i] - mu[, i]
    if (!previous[i]) return(stats::dnorm(residual, 0, sigma, log = TRUE))
    k      <- back[i]
    before <- y[previous[i]] - mu[, previous[i]]
    growth <- rowSums(outer(phi^2, seq_len(k) - 1L, "^"))
    stats::dnorm(residual, phi^k * before, sigma * sqrt(growth), log = TRUE)
  }, numeric(length(phi)))
}
