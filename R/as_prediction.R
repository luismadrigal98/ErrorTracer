# R/as_prediction.R -- as_et_prediction(), as_et_prediction_list(): build the
# prediction objects from posterior draws made outside brms.
#
# et_predict() needs a brms fit because it generates the draws itself. Every
# stage after it (credible intervals, the variance budget, calibration, PIT,
# skill and shelf life) only reads draw matrices, so a model that brms cannot
# express, such as a marginalized Stan program with a hand-derived predictive
# distribution, can enter the pipeline at that point instead. These
# constructors take the draws, run the same internal helpers et_predict() uses
# (.compute_ci, .inflate_env_predictive, .decompose_from_arrays), and return
# objects every downstream method accepts.

# ******************************************************************************
# as_et_prediction(): one prediction object from draw matrices
# ______________________________________________________________________________

#' Build a prediction from posterior draws of an external model
#'
#' Turns posterior draws made outside \code{brms} into the \code{et_prediction}
#' object that \code{\link{et_predict}} returns, so that
#' \code{\link{decompose_uncertainty}}, \code{\link{et_calibrate}},
#' \code{\link{et_pit}}, \code{\link{et_skill_score}} and
#' \code{\link{shelf_life}} can score a model the package did not fit. Use it
#' when the model cannot be written as a \code{brms} formula (otherwise
#' \code{\link{as_et_model}} and \code{\link{et_predict}} are simpler), for
#' example a marginalized Stan program whose predictive distribution is derived
#' by hand.
#'
#' @section What to supply:
#' Two matrices with one row per posterior draw and one column per
#' observation, matched row for row (row \eqn{s} of both comes from the same
#' parameter draw):
#' \describe{
#'   \item{\code{posterior_predict}}{Draws of the response:
#'     \eqn{\tilde y^{(s)} = \mu^{(s)} + \varepsilon^{(s)}}, with the drivers
#'     at their supplied values.}
#'   \item{\code{posterior_linpred}}{The mean \eqn{\mu^{(s)}} of each draw on
#'     the response scale: everything in the prediction except the residual
#'     \eqn{\varepsilon^{(s)}}.}
#' }
#' The variance budget follows from them as in \code{et_predict()}: parameter
#' variance is the variance of \eqn{\mu} across draws, residual variance is the
#' expected within-draw variance of \eqn{\varepsilon}, and \code{total_var} is
#' the measured variance of the predictive draws, so \code{closure_gap}
#' reports how well the two components account for it.
#'
#' Whatever the model conditions on belongs in \eqn{\mu}. If the predictive
#' mean of draw \eqn{s} includes a term from the training residuals (for
#' instance a noise shock shared between the last training observation and the
#' first forecast), include that term in \code{posterior_linpred}; it is then
#' counted as parameter variance, which is what it is.
#'
#' @section Driver uncertainty:
#' Supply \code{env_linpred}, the mean of each draw recomputed with the drivers
#' perturbed by their uncertainty (matched row for row with the other two
#' matrices). The environmental component is then
#' \eqn{\mathrm{Var}(\mu_{env}) - \mathrm{Var}(\mu)}, and the reported
#' predictive draws are \eqn{\mu_{env}^{(s)} + (\tilde y^{(s)} - \mu^{(s)})},
#' the construction \code{et_predict()} uses for Gaussian models. It is exact
#' when the residual is additive and does not depend on the mean; for a model
#' where it does, generate env-inclusive predictive draws yourself and pass
#' them as \code{posterior_predict} without \code{env_linpred}.
#'
#' @section What the object cannot do:
#' It carries draws, not a fit, so \code{\link{et_sobol}} (which re-evaluates
#' the model at new parameter and driver values) refuses it. The training
#' response, when given, is stored so that \code{et_skill_score()} can build
#' its climatology null and \code{shelf_life()} its default
#' \code{response_scale}; without it, supply \code{climatology} and
#' \code{response_scale} to those functions directly.
#'
#' @param posterior_predict Numeric matrix \code{[n_draws x n_obs]} of
#'   posterior predictive draws. A vector is read as one observation.
#' @param posterior_linpred Numeric matrix of the same shape: the response-scale
#'   mean of each draw.
#' @param env_linpred Optional numeric matrix of the same shape: the mean of
#'   each draw with the drivers perturbed by their uncertainty. \code{NULL}
#'   (the default) means no driver uncertainty, and \code{env_var} is zero.
#' @param residual_var Optional expected residual variance per observation,
#'   \eqn{E_s[\mathrm{Var}(\varepsilon \mid s)]}: a single number or one value
#'   per observation. Supply it when the model gives it in closed form, which
#'   removes its Monte Carlo error from the budget. Defaults to the estimate
#'   from the draws, \code{colMeans((posterior_predict - posterior_linpred)^2)}.
#' @param newdata Optional data frame with one row per observation, in the
#'   column order of the draw matrices. Carries the time column that
#'   \code{shelf_life()} and \code{et_skill_score()} read (\code{time_col}) and
#'   anything else worth keeping beside the prediction. Defaults to a single
#'   \code{obs_id} column.
#' @param response_col Optional name of the response column. Lets
#'   \code{et_calibrate()}, \code{et_pit()} and \code{et_skill_score()} find
#'   the observed values without being told.
#' @param training_response Optional numeric vector of the response values the
#'   model was fitted to. Requires \code{response_col}.
#' @param ci_levels Numeric vector of credible-interval levels. The default
#'   includes 0.90, the level \code{shelf_life()} reads unless told otherwise.
#' @param interval_type \code{"predictive"} (default) builds the intervals from
#'   the predictive draws; \code{"linpred"} builds them from the mean draws,
#'   as in \code{et_predict()}.
#' @param include_env_in_ci Logical. Whether the predictive draws, and so the
#'   intervals, PIT and skill, include driver uncertainty. Defaults to
#'   \code{TRUE} when \code{env_linpred} is given.
#' @param var_trim Winsorizing fraction for the variance components, as in
#'   \code{et_predict()}. The default 0 uses plain sample variances.
#' @return An \code{et_prediction} object with the same fields as
#'   \code{et_predict()} returns, plus \code{source = "external"}. Its
#'   \code{model} slot is a minimal stand-in holding only the response formula
#'   and training data.
#' @seealso \code{\link{as_et_prediction_list}} to group several predictions;
#'   \code{\link{et_predict}} for models fitted with \code{brms}.
#' @examples
#' set.seed(1)
#' S <- 1000; n <- 5
#' beta  <- rnorm(S, 0.5, 0.1)                  # posterior draws of a slope
#' x_new <- seq(1, 2, length.out = n)
#' mu    <- outer(beta, x_new)                  # mean of each draw
#' y_rep <- mu + matrix(rnorm(S * n, sd = 0.3), S)
#'
#' pred <- as_et_prediction(y_rep, mu, residual_var = 0.3^2,
#'                          newdata = data.frame(year = 2021 + seq_len(n)),
#'                          response_col = "y",
#'                          training_response = rnorm(40, 0.6, 0.4))
#' decompose_uncertainty(pred)
#' observed <- data.frame(y = 0.5 * x_new + rnorm(n, sd = 0.3))
#' et_calibrate(pred, observed)
#' shelf_life(pred, time_col = "year")
#' @export
as_et_prediction <- function(posterior_predict, posterior_linpred,
                             env_linpred = NULL, residual_var = NULL,
                             newdata = NULL, response_col = NULL,
                             training_response = NULL,
                             ci_levels = c(0.5, 0.8, 0.9, 0.95),
                             interval_type = c("predictive", "linpred"),
                             include_env_in_ci = NULL,
                             var_trim = 0) {
  interval_type <- match.arg(interval_type)

  pp <- .as_draw_matrix(posterior_predict, "posterior_predict")
  mu <- .as_draw_matrix(posterior_linpred, "posterior_linpred")
  .check_same_shape(mu, pp, "posterior_linpred")
  n_draws <- nrow(pp)
  n_obs   <- ncol(pp)
  if (n_draws < 2L) {
    stop("as_et_prediction() needs at least two draws; got ", n_draws, ".")
  }

  has_env <- !is.null(env_linpred)
  mu_env  <- if (has_env) .as_draw_matrix(env_linpred, "env_linpred") else mu
  if (has_env) .check_same_shape(mu_env, pp, "env_linpred")
  include_env_in_ci <- if (is.null(include_env_in_ci)) has_env
                       else isTRUE(include_env_in_ci)

  if (!is.numeric(var_trim) || length(var_trim) != 1L ||
      is.na(var_trim) || var_trim < 0 || var_trim >= 0.5) {
    stop("var_trim must be a single number in [0, 0.5).")
  }
  if (!is.numeric(ci_levels) || !length(ci_levels) || anyNA(ci_levels) ||
      any(ci_levels <= 0 | ci_levels >= 1)) {
    stop("ci_levels must be numbers strictly between 0 and 1.")
  }

  # The residual component. A closed form from the caller is preferred: the
  # draw-based estimate carries Monte Carlo error that then shows up in
  # closure_gap as well as in the component itself.
  if (is.null(residual_var)) {
    residual_var <- colMeans((pp - mu)^2)
  } else {
    if (!is.numeric(residual_var) || anyNA(residual_var) ||
        any(!is.finite(residual_var)) || any(residual_var < 0) ||
        !length(residual_var) %in% c(1L, n_obs)) {
      stop("residual_var must be one non-negative number or one per ",
           "observation (", n_obs, ").")
    }
    residual_var <- rep_len(as.numeric(residual_var), n_obs)
  }

  if (is.null(newdata)) {
    newdata <- data.frame(obs_id = seq_len(n_obs))
  } else {
    if (!is.data.frame(newdata)) stop("newdata must be a data.frame.")
    if (nrow(newdata) != n_obs) {
      stop("newdata has ", nrow(newdata), " row(s) but the draw matrices ",
           "have ", n_obs, " column(s); they must match one to one.")
    }
  }

  model <- .external_model_stub(response_col, training_response)

  # Same construction and helpers as et_predict(), so an object built here and
  # one built there from the same draws are identical in everything they share.
  pp_env           <- if (has_env) .inflate_env_predictive(mu_env, pp, mu) else pp
  predictive_draws <- if (include_env_in_ci) pp_env else pp
  ci_draws         <- if (interval_type == "predictive") predictive_draws else mu
  ci_df            <- .compute_ci(ci_draws, ci_levels)

  decomp <- .decompose_from_arrays(
    pp           = pp,
    pp_env       = pp_env,
    mu_draws     = mu,
    mu_perturbed = mu_env,
    mu_draws_sub = mu,
    family       = list(family = "gaussian"),
    disp_draws   = list(),
    has_autocor  = FALSE,
    var_trim     = var_trim,
    residual_var = residual_var
  )

  structure(
    list(
      posterior_predict  = pp,
      posterior_linpred  = mu,
      lp_perturbed       = if (has_env) mu_env else NULL,
      predictive_draws   = predictive_draws,
      sigma_draws        = NULL,
      credible_intervals = ci_df,
      decomposition      = decomp,
      newdata            = newdata,
      model              = model,
      env_noise          = NULL,
      env_cov            = NULL,
      env_dist           = NULL,
      env_ensemble       = NULL,
      n_draws            = n_draws,
      n_perturb          = n_draws,
      interval_type      = interval_type,
      include_env_in_ci  = include_env_in_ci,
      source             = "external"
    ),
    class = "et_prediction"
  )
}

# ******************************************************************************
# as_et_prediction_list(): group several predictions
# ______________________________________________________________________________

#' Group predictions built from external draws
#'
#' Collects \code{et_prediction} objects, typically from
#' \code{\link{as_et_prediction}}, into the \code{et_prediction_list} that
#' \code{et_predict()} returns for a grouped model, so that the calibration,
#' PIT, skill and shelf-life methods report one result per group.
#'
#' Grouping matters for \code{\link{shelf_life}}, which reads the rows of a
#' prediction as consecutive forecast periods: a prediction whose rows are many
#' units observed at the same time (genetic loci, sites, species) has to be
#' split into one prediction per unit, each holding that unit's forecast
#' horizons, before its shelf life means anything.
#'
#' Each group's \code{newdata} receives the grouping column, set to the group's
#' name, if it does not already carry it; if it does, every value must equal
#' the name. The grouped methods match observed values to groups through that
#' column, so \code{observed} must carry it too.
#'
#' @param predictions A named list of \code{et_prediction} objects. A
#'   \code{NULL} element is kept and skipped downstream, as for a group whose
#'   prediction failed in \code{et_predict()}.
#' @param grouping Name of the grouping column.
#' @return An \code{et_prediction_list}.
#' @seealso \code{\link{as_et_prediction}}.
#' @examples
#' set.seed(2)
#' one_unit <- function(slope) {
#'   mu <- outer(rnorm(500, slope, 0.05), 1:3)
#'   as_et_prediction(mu + matrix(rnorm(1500, sd = 0.2), 500), mu,
#'                    residual_var = 0.04,
#'                    newdata = data.frame(year = 2023:2025),
#'                    response_col = "y")
#' }
#' preds <- as_et_prediction_list(list(locus_a = one_unit(0.1),
#'                                     locus_b = one_unit(-0.2)),
#'                                grouping = "locus")
#' shelf_life(preds, response_scale = c(-1, 1), time_col = "year")
#' @export
as_et_prediction_list <- function(predictions, grouping = "group") {
  if (!is.list(predictions) || inherits(predictions, "et_prediction") ||
      !length(predictions)) {
    stop("predictions must be a non-empty list of et_prediction objects.")
  }
  nm <- names(predictions)
  if (is.null(nm) || anyNA(nm) || any(nm == "") || anyDuplicated(nm)) {
    stop("predictions must be named, with unique, non-empty group names.")
  }
  if (!is.character(grouping) || length(grouping) != 1L || is.na(grouping) ||
      grouping == "") {
    stop("grouping must be a single column name.")
  }

  for (g in nm) {
    p <- predictions[[g]]
    if (is.null(p)) next
    if (!inherits(p, "et_prediction")) {
      stop("Element '", g, "' is not an et_prediction.")
    }
    nd <- p$newdata
    if (grouping %in% colnames(nd)) {
      if (!all(as.character(nd[[grouping]]) == g)) {
        stop("Element '", g, "' has a '", grouping, "' column whose values ",
             "differ from its name.")
      }
    } else {
      nd[[grouping]] <- rep(g, nrow(nd))
    }
    predictions[[g]]$newdata <- nd
  }

  parts <- Filter(Negate(is.null), lapply(predictions, `[[`, "newdata"))
  cols  <- lapply(parts, colnames)
  if (length(unique(lapply(cols, sort))) > 1L) {
    stop("The groups' newdata have different columns; give every group the ",
         "same columns so they can be stacked.")
  }
  newdata <- do.call(rbind, lapply(parts, function(d) d[, cols[[1]], drop = FALSE]))
  rownames(newdata) <- NULL

  structure(
    list(
      predictions = predictions,
      grouping    = grouping,
      newdata     = newdata
    ),
    class = "et_prediction_list"
  )
}

# ******************************************************************************
# Internal helpers
# ______________________________________________________________________________

# A numeric draw matrix [n_draws x n_obs] with no missing or infinite values.
# A plain vector is one observation's draws.
.as_draw_matrix <- function(x, arg) {
  if (is.data.frame(x)) x <- as.matrix(x)
  if (is.null(dim(x))) x <- matrix(x, ncol = 1L)
  if (!is.numeric(x) || length(dim(x)) != 2L) {
    stop(arg, " must be a numeric matrix [draws x observations].")
  }
  if (anyNA(x) || any(!is.finite(x))) {
    stop(arg, " contains missing or infinite values.")
  }
  storage.mode(x) <- "double"
  dimnames(x) <- NULL
  x
}

.check_same_shape <- function(x, ref, arg) {
  if (!identical(dim(x), dim(ref))) {
    stop(arg, " is ", nrow(x), " x ", ncol(x), " but posterior_predict is ",
         nrow(ref), " x ", ncol(ref), "; the matrices must be matched row for ",
         "row (same draws) and column for column (same observations).")
  }
}

# The model slot of an external prediction. The downstream methods read only
# $formula (for the response column) and $data (for the training response);
# $fit is NULL so anything that needs a fitted model can say so.
.external_model_stub <- function(response_col, training_response) {
  if (!is.null(response_col) &&
      (!is.character(response_col) || length(response_col) != 1L ||
       is.na(response_col) || response_col == "")) {
    stop("response_col must be a single column name.")
  }
  if (!is.null(training_response)) {
    if (is.null(response_col)) {
      stop("training_response needs response_col, the name to store it under.")
    }
    if (!is.numeric(training_response)) {
      stop("training_response must be numeric.")
    }
  }
  formula <- if (is.null(response_col)) NULL
             else stats::as.formula(paste0("`", response_col, "` ~ 1"),
                                    env = baseenv())
  data <- if (is.null(training_response)) NULL else {
    d <- data.frame(as.numeric(training_response))
    names(d) <- response_col
    d
  }
  structure(list(formula = formula, data = data, fit = NULL),
            class = "et_external_model")
}
