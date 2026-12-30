# R/skill.R -- et_skill_score(): null-model-relative forecast skill.
#
# Shelf life (shelf_life.R) measures forecast PRECISION on the response scale.
# It is deliberately a complement to an ACCURACY-relative forecast limit: a
# precise forecast can still be wrong. Following the ecological-forecasting
# convention (Petchey et al. 2015; Wesselkamp et al. 2025; the NEON challenge),
# et_skill_score() scores the model against a sensible NULL model -- a random
# walk (persistence) or climatology -- with the continuous ranked probability
# score (CRPS), and reports the null-relative forecast limit: the lead time at
# which the model stops beating the null. Coupling the two (see the `skill`
# gate in shelf_life()) prevents a precise-but-biased forecast from passing.

#' Null-model-relative forecast skill (CRPS)
#'
#' Scores a forecast against a null model with the continuous ranked
#' probability score (CRPS) and returns the per-lead-time skill,
#' \eqn{1 - \mathrm{CRPS_{model}} / \mathrm{CRPS_{null}}} (positive when the
#' model beats the null).  This is the accuracy-relative counterpart to
#' \code{\link{shelf_life}}'s precision criterion; report both.  The
#' \strong{forecast limit} --- the first lead time beginning a sustained run of
#' non-skillful periods --- is attached as an attribute.
#'
#' @section Lead time of the random-walk null:
#' The variance of the \code{"random_walk"} null grows in proportion to the
#' lead time, so the null, and the skill measured against it, are only as good
#' as the lead times.
#' \describe{
#'   \item{Without \code{time_col}}{Every row is one step.  The lead time is the
#'     row index and the SD per step is \code{sd(diff(y))}, with \code{y} the
#'     training response in row order.  Use this only for evenly spaced data
#'     whose forecasts start one step after training.}
#'   \item{With \code{time_col}, also present in the training data}{The lead
#'     time is the time elapsed since the last training observation, and the SD
#'     per unit of time is \code{sd(diff(y) / sqrt(diff(t)))}, with \code{y} and
#'     \code{t} the training response and times in time order.  Gaps of any
#'     length are allowed.  \code{\link{et_fit}} keeps every column of its
#'     \code{data}, so the time column has to be there but not in the formula.
#'     When the steps are even and the forecasts start one step after training,
#'     this null equals the one above.}
#'   \item{With \code{time_col}, but no training times}{This is the case for
#'     \code{\link{as_et_prediction}}, and for \code{\link{as_et_model}} when
#'     the formula does not use the time column and \code{data} is not supplied.
#'     Supply \code{rw_start_time} and \code{rw_sd}.  Otherwise, evenly spaced
#'     forecasts are assumed to start one step after training, and training to
#'     have the same spacing, with a message that says so; unevenly spaced
#'     forecasts are an error, because nothing then fixes the lead times.}
#' }
#' The walk describes a single series.  Training rows with a missing response
#' are skipped, so they count as a gap.  Training times may not repeat, unless
#' \code{rw_sd} and \code{rw_start} are both supplied, and every forecast must
#' come after the last training observation.
#'
#' @param predictions An \code{et_prediction} or \code{et_prediction_list}.
#' @param observed A \code{data.frame} of true responses positionally matched to
#'   \code{predictions$newdata} (with the grouping column for grouped input).
#' @param response_col Character.  Response column name; inferred from the model
#'   formula when \code{NULL}.
#' @param time_col Character.  Optional time column in \code{newdata}: a number,
#'   a \code{Date} or a \code{POSIXct} date-time.  It gives the \code{time} axis
#'   and the lead times of the \code{"random_walk"} null, both of which are
#'   otherwise the row index.
#' @param null Character.  The null model: \code{"climatology"} (default; the
#'   unconditional response distribution) or \code{"random_walk"} (persistence:
#'   the last observed value carried forward with variance growing linearly with
#'   lead time).
#' @param climatology Optional numeric vector giving the climatological
#'   reference distribution.  Defaults to the training response values.
#' @param rw_sd,rw_start Optional innovation SD and start value of the random
#'   walk.  \code{rw_sd} is the SD of the change over one unit of
#'   \code{time_col} (one day for a \code{Date}, one second for a date-time), or
#'   over one row when \code{time_col} is not given.  They default to the SD
#'   estimated from the training response, as described below, and to its last
#'   value.
#' @param min_run Integer.  Number of \emph{consecutive} non-skillful periods
#'   required before the forecast limit is declared (default \code{2}).  Skill
#'   near zero crosses by chance, and a bare first-crossing rule
#'   (\code{min_run = 1}, the previous behavior) promotes a lone dip to a
#'   horizon --- the same failure mode \code{\link{shelf_life}} guards against.
#'   Isolated dips are still reported via \code{n_below} / \code{first_below}.
#' @param rw_start_time Optional time at which the random walk starts, on the
#'   scale of \code{time_col}.  Defaults to the time of the last training
#'   observation when the training data carry \code{time_col}; if the walk
#'   starts anywhere else, supply \code{rw_start} too.  Use \code{0} when
#'   \code{time_col} already holds lead times.
#' @param ... Unused.
#' @return A \code{data.frame} with columns \code{obs_id}, \code{time},
#'   \code{crps_model}, \code{crps_null}, \code{skill}, and \code{skillful}
#'   (\code{skill > 0}); a leading \code{group} column for grouped input.  The
#'   attribute \code{"forecast_limit"} holds a list with the null-relative
#'   horizon, its \code{type} (\code{"observed"} or \code{"lower_bound"}), and
#'   the diagnostics \code{n_below}, \code{first_below} and \code{min_run};
#'   or is per-group for grouped input.
#' @seealso \code{\link{shelf_life}}, \code{\link{et_calibrate}}
#' @export
et_skill_score <- function(predictions, observed, response_col = NULL,
                           time_col = NULL,
                           null = c("climatology", "random_walk"),
                           climatology = NULL, rw_sd = NULL, rw_start = NULL,
                           min_run = 2L, rw_start_time = NULL, ...) {
  UseMethod("et_skill_score")
}

#' @export
et_skill_score.et_prediction <- function(predictions, observed,
                                          response_col = NULL, time_col = NULL,
                                          null = c("climatology", "random_walk"),
                                          climatology = NULL, rw_sd = NULL,
                                          rw_start = NULL, min_run = 2L,
                                          rw_start_time = NULL, ...) {
  null <- match.arg(null)
  response_col <- .resolve_response_col(response_col, predictions$model)
  if (nrow(observed) != nrow(predictions$newdata)) {
    stop("observed must have the same number of rows as newdata (",
         nrow(predictions$newdata), "), got ", nrow(observed), ".")
  }
  y_true <- observed[[response_col]]
  if (is.null(y_true)) {
    stop("Column '", response_col, "' not found in observed data.frame.")
  }
  train_resp <- .training_response(predictions$model, response_col)

  res <- .compute_skill(
    draws         = predictions$predictive_draws %||% predictions$posterior_predict,
    y_true        = y_true,
    newdata       = predictions$newdata,
    time_col      = time_col,
    null          = null,
    train_resp    = train_resp,
    train_time    = .training_time(predictions$model, time_col),
    climatology   = climatology,
    rw_sd         = rw_sd,
    rw_start      = rw_start,
    rw_start_time = rw_start_time,
    min_run       = min_run
  )
  if (!is.null(res$note)) .et_warn(res$note)
  structure(res$df, forecast_limit = res$limit, null_model = null)
}

#' @export
et_skill_score.et_prediction_list <- function(predictions, observed,
                                               response_col = NULL,
                                               time_col = NULL,
                                               null = c("climatology", "random_walk"),
                                               climatology = NULL, rw_sd = NULL,
                                               rw_start = NULL, min_run = 2L,
                                               rw_start_time = NULL, ...) {
  null <- match.arg(null)
  grouping <- predictions$grouping
  if (!grouping %in% colnames(observed)) {
    stop("Grouping column '", grouping, "' not found in observed.")
  }
  limit_by_group <- list()
  notes <- character(0)
  parts <- lapply(names(predictions$predictions), function(g) {
    pred <- predictions$predictions[[g]]
    if (is.null(pred)) return(NULL)
    obs_g <- observed[observed[[grouping]] == g, , drop = FALSE]
    if (nrow(obs_g) == 0) return(NULL)
    rc <- .resolve_response_col(response_col, pred$model)
    y_true <- obs_g[[rc]]
    if (is.null(y_true) || length(y_true) != nrow(pred$newdata)) return(NULL)
    res <- .compute_skill(
      draws       = pred$predictive_draws %||% pred$posterior_predict,
      y_true      = y_true, newdata = pred$newdata, time_col = time_col,
      null = null, train_resp = .training_response(pred$model, rc),
      train_time = .training_time(pred$model, time_col),
      climatology = climatology, rw_sd = rw_sd, rw_start = rw_start,
      rw_start_time = rw_start_time, min_run = min_run)
    limit_by_group[[g]] <<- res$limit
    notes <<- c(notes, res$note)
    cbind(data.frame(group = g, stringsAsFactors = FALSE), res$df)
  })
  # Once per distinct note, not once per group: there may be thousands of them.
  for (note in unique(notes)) .et_warn(note)
  out <- do.call(rbind, Filter(Negate(is.null), parts))
  structure(out, forecast_limit_by_group = limit_by_group, null_model = null)
}

# --- internals ---------------------------------------------------------------

.training_response <- function(model, response_col) {
  if (is.null(model) || is.null(model$data) ||
      !response_col %in% colnames(model$data)) {
    return(NULL)
  }
  as.numeric(model$data[[response_col]])
}

# Times of the training rows, or NULL when the model does not carry them.
.training_time <- function(model, time_col) {
  if (is.null(time_col)) NULL else model$data[[time_col]]
}

# What a time column holds. Elapsed time exists for numbers, dates and
# date-times; anything else (including no column at all) only labels the rows.
.time_kind <- function(x) {
  if (inherits(x, "Date")) {
    "date"
  } else if (inherits(x, "POSIXct")) {
    "date-time"
  } else if (is.numeric(x)) {
    "number"
  } else {
    "label"
  }
}

# The random-walk (persistence) null: the last training value carried forward,
# with a variance that grows in proportion to the time elapsed since it was
# observed. Returns the center of the forecast, its SD at every forecast row,
# and a note when the lead times rest on an assumption the caller should see.
#
# One formula covers every case because the training and the forecast rows are
# first put on a common time axis: their times, or row numbers when there are no
# usable times. The SD is per unit of that same axis, so an SD per row can never
# meet a lead time in years.
.random_walk_null <- function(newdata, time_col, train_time, train_resp,
                              rw_sd, rw_start, rw_start_time) {
  times <- if (is.null(time_col)) NULL else newdata[[time_col]]
  kind  <- .time_kind(times)
  note  <- NULL
  end_time <- NULL                 # end of training, when its rows have no times
  has_train_time <- !is.null(train_time) && !is.null(train_resp) &&
    any(!is.na(train_time) & !is.na(train_resp))

  # Numeric times in the units of time_col (days for dates, seconds for
  # date-times). Converted before any differencing, because diff() on
  # date-times picks its own units.
  as_time <- function(x, what) {
    if (.time_kind(x) != kind) {
      stop("random_walk null: ", what, " must be a ", kind, ", as '", time_col,
           "' is in newdata.")
    }
    as.numeric(x)
  }

  if (kind == "label") {
    if (!is.null(rw_start_time)) {
      stop("rw_start_time needs time_col to name a numeric or date column of ",
           "newdata.")
    }
    if (!is.null(time_col)) {
      note <- paste0("random_walk null: '", time_col, "' is ",
                     if (is.null(times)) "not a column of newdata"
                     else "not a number or a date",
                     ", so every row is counted as one step of lead time.")
    }
    train_time <- seq_along(train_resp)
    end_time   <- length(train_resp)
    times      <- end_time + seq_len(nrow(newdata))
  } else {
    times <- as_time(times, time_col)
    if (anyNA(times)) {
      stop("random_walk null: '", time_col, "' is missing in ",
           sum(is.na(times)), " forecast row(s), which leaves them without a ",
           "lead time.")
    }
    if (!is.null(rw_start_time)) {
      if (length(rw_start_time) != 1L || is.na(rw_start_time)) {
        stop("rw_start_time must be a single time.")
      }
      rw_start_time <- as_time(rw_start_time, "rw_start_time")
    }
    if (has_train_time) {
      train_time <- as_time(train_time,
                            paste0("'", time_col, "' in the training data"))
    } else if (!is.null(rw_start_time)) {
      if (is.null(rw_sd)) {
        stop("random_walk null: the training times are unknown, so the SD per ",
             "unit of '", time_col, "' cannot be estimated. Supply rw_sd ",
             "along with rw_start_time.")
      }
      train_time <- seq_along(train_resp)       # only the order is used
    } else {
      # Nothing says when training ended or how it was spaced. Even forecasts
      # suggest an answer: one step earlier, at the same spacing. "Even"
      # allows 10%, so that calendar months and years pass; that moves the SD
      # by at most 5%.
      gap  <- diff(sort(unique(times)))
      step <- if (length(gap)) mean(gap) else 1
      if (any(abs(gap / step - 1) > 0.1)) {
        stop("random_walk null: the forecasts are unevenly spaced in '",
             time_col, "' and the training times are unknown, so the lead ",
             "times cannot be worked out. Keep '", time_col, "' in the ",
             "training data, or supply rw_start_time (the time of the last ",
             "training observation) and rw_sd (the SD of the change over one ",
             "unit of '", time_col, "').")
      }
      end_time   <- min(times) - step
      train_time <- end_time - step * (rev(seq_along(train_resp)) - 1)
      note <- paste0("random_walk null: no training times found for '",
                     time_col, "', so training is assumed to end one step ",
                     "before the first forecast and to have the same spacing ",
                     "as the forecasts. If that is wrong, keep '", time_col,
                     "' in the training data, or supply rw_start_time and ",
                     "rw_sd.")
    }
  }

  # The training series in time order, without rows that lack a value or a time.
  used <- which(!is.na(train_time) & !is.na(train_resp))
  used <- used[order(train_time[used])]
  t_tr <- train_time[used]
  y_tr <- train_resp[used]

  if (anyDuplicated(t_tr) && (is.null(rw_sd) || is.null(rw_start))) {
    stop("random_walk null: '", time_col, "' repeats in the training data, ",
         "but a random walk describes one series with one value at a time. ",
         "Score one series per prediction (see the grouping argument of ",
         "et_fit()), or supply rw_sd and rw_start.")
  }
  # The walk starts at the last training observation. A start value supplied by
  # the caller for training rows without times belongs to the end of training.
  if (is.null(rw_start_time)) {
    rw_start_time <- if (is.null(end_time) || is.null(rw_start)) {
      t_tr[length(t_tr)]
    } else {
      end_time
    }
  }
  if (is.null(rw_start)) {
    if (!length(y_tr)) stop("random_walk null needs training data or rw_start.")
    rw_start <- y_tr[length(y_tr)]
  }
  if (is.null(rw_sd)) {
    if (length(y_tr) < 3L) {
      stop("random_walk null needs training data or rw_sd.")
    }
    rw_sd <- stats::sd(diff(y_tr) / sqrt(diff(t_tr)))
  }

  lead <- times - rw_start_time
  if (any(lead <= 0)) {
    stop("random_walk null: ", sum(lead <= 0), " forecast row(s) are not ",
         "later in '", time_col, "' than the last training observation (or ",
         "rw_start_time), so they have no lead time. If '", time_col, "' ",
         "already holds lead times, set rw_start_time = 0.")
  }
  list(center = rw_start, sd = rw_sd * sqrt(lead), note = note)
}

.compute_skill <- function(draws, y_true, newdata, time_col, null,
                           train_resp, train_time, climatology, rw_sd, rw_start,
                           rw_start_time, min_run = 2L) {
  n    <- length(y_true)
  note <- NULL
  time_vals <- if (!is.null(time_col) && time_col %in% colnames(newdata)) {
    newdata[[time_col]]
  } else {
    seq_len(n)
  }

  crps_model <- vapply(seq_len(n), function(i) {
    yi <- y_true[i]
    if (is.na(yi)) return(NA_real_)
    col <- draws[, i]; col <- col[!is.na(col)]
    if (length(col) == 0L) return(NA_real_) else .crps_sample(col, yi)
  }, numeric(1))

  if (null == "climatology") {
    ref <- climatology %||% train_resp
    if (is.null(ref) || length(ref) < 2L) {
      stop("climatology null needs a reference distribution; supply ",
           "`climatology=` or ensure the model carries training data.")
    }
    crps_null <- vapply(y_true, function(yi)
      if (is.na(yi)) NA_real_ else .crps_sample(ref, yi), numeric(1))
  } else {                                   # random_walk (persistence)
    rw   <- .random_walk_null(newdata, time_col, train_time, train_resp,
                              rw_sd, rw_start, rw_start_time)
    note <- rw$note
    crps_null <- vapply(seq_len(n), function(i)
      if (is.na(y_true[i])) NA_real_
      else .crps_norm(y_true[i], rw$center, rw$sd[i]), numeric(1))
  }

  skill <- 1 - crps_model / crps_null
  df <- data.frame(
    obs_id = seq_len(n), time = time_vals,
    crps_model = crps_model, crps_null = crps_null,
    skill = skill, skillful = skill > 0,
    stringsAsFactors = FALSE
  )

  # Forecast limit: the first lead time beginning a SUSTAINED run of
  # non-skillful periods. A bare first-crossing rule has the same failure mode
  # here that it has in shelf_life(): when skill hovers near zero without
  # trending, one lead dips below by chance and is promoted to "the horizon".
  # Kyoto against climatology is a live example -- mean skill is comfortably
  # positive across the window, yet a single negative lead would set the limit
  # at the seventh forecast year. Isolated dips are still reported, as
  # diagnostics, so they are visible rather than silently load-bearing.
  not_ok      <- !df$skillful & !is.na(df$skill)
  first_below <- if (any(not_ok)) df$time[which(not_ok)[1]] else NA
  idx         <- .first_sustained_index(not_ok, min_run)
  limit <- if (!is.na(idx)) {
    list(value = df$time[idx], type = "observed",
         n_below = sum(not_ok), first_below = first_below, min_run = min_run,
         description = paste0("Model stops beating the ", null,
                              " null at time ", df$time[idx],
                              " (sustained over ", min_run, " periods)."))
  } else {
    list(value = NA_real_, type = "lower_bound",
         n_below = sum(not_ok), first_below = first_below, min_run = min_run,
         description = paste0("Model beats the ", null,
                              " null throughout (limit > ", max(df$time),
                              "); ", sum(not_ok), " isolated non-skillful ",
                              "period(s) did not persist for ", min_run, "."))
  }
  list(df = df, limit = limit, note = note)
}

# CRPS of an empirical sample x against observation y (O(S log S) estimator).
.crps_sample <- function(x, y) {
  S  <- length(x)
  xs <- sort(x)
  mean(abs(x - y)) - sum((2 * seq_len(S) - S - 1) * xs) / S^2
}

# CRPS of a Normal(mu, sigma) predictive against observation y (closed form).
.crps_norm <- function(y, mu, sigma) {
  if (sigma <= 0) return(abs(y - mu))
  z <- (y - mu) / sigma
  sigma * (z * (2 * stats::pnorm(z) - 1) + 2 * stats::dnorm(z) - 1 / sqrt(pi))
}
