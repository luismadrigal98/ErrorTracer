# R/sobol.R -- et_sobol(): optional global (variance-based) sensitivity.
#
# The default decomposition (decompose_uncertainty) is a fast, interpretable
# ADDITIVE budget. It is exact under a linear link with independent factors,
# but -- as a reviewer noted -- a sequential additive split can be sensitive to
# interactions between the parameter and driver factors (e.g. under a non-linear
# inverse link, or with correlated drivers). et_sobol() provides the general,
# order-independent alternative: a variance-based (Sobol) decomposition of the
# predictive MEAN into first-order parameter and environmental contributions
# PLUS their interaction, using the Saltelli (2010) / Jansen estimators. The
# residual (within-draw family variance) is reported alongside so the full
# predictive variance is Var(mu) + residual, with Var(mu) split by Sobol.

#' Global (Sobol) variance-based sensitivity of the predictive mean
#'
#' An optional, order-independent alternative to the additive budget from
#' \code{\link{decompose_uncertainty}}.  Decomposes the variance of the
#' response-scale predictive mean \eqn{\mu = g^{-1}(\eta)} into first-order
#' \strong{parameter} and \strong{environmental} (driver) Sobol indices plus
#' their \strong{interaction}, by independently resampling the parameter draws
#' and the predictor perturbations (Saltelli 2010 first-order; Jansen
#' total-order).  Unlike the sequential additive split, this is insensitive to
#' the order in which factors are added and makes any parameter\eqn{\times}driver
#' interaction explicit --- the general case a non-linear link or correlated
#' drivers can produce.
#'
#' @param predictions An \code{et_prediction} that was produced with non-zero
#'   \code{env_noise} (the environmental factor needs a perturbation scale).
#'   The noise has the correlation (\code{env_cov}) and the distributions
#'   (\code{env_dist}) given to \code{\link{et_predict}}.  A prediction made with
#'   \code{env_ensemble} is refused.
#' @param n_sobol Integer.  Base sample size for the Sobol estimator (default
#'   1024).  Total model evaluations per observation are \code{4 * n_sobol}.
#' @param seed Optional integer for reproducible sampling.
#' @param ... Unused.
#' @return A \code{data.frame} with one row per forecast observation:
#'   \describe{
#'     \item{obs_id}{Observation index.}
#'     \item{S_param, S_env}{First-order Sobol indices (fraction of the
#'       predictive-mean variance from parameters / drivers alone).}
#'     \item{ST_param, ST_env}{Total-order indices (including interactions).}
#'     \item{interaction}{\code{1 - S_param - S_env}: the share of
#'       predictive-mean variance attributable to the parameter\eqn{\times}driver
#'       interaction.}
#'     \item{var_mu}{Variance of the predictive mean (the quantity being
#'       decomposed), on the scale of the response: counts for a binomial.}
#'     \item{residual_var}{Mean within-draw family variance (the irreducible
#'       part; \code{var_mu + residual_var} approximates the total predictive
#'       variance).}
#'   }
#' @seealso \code{\link{decompose_uncertainty}} (the default additive budget).
#' @export
et_sobol <- function(predictions, n_sobol = 1024L, seed = NULL, ...) {
  UseMethod("et_sobol")
}

#' @export
et_sobol.et_prediction <- function(predictions, n_sobol = 1024L, seed = NULL, ...) {
  if (!is.null(seed)) set.seed(seed)
  n_sobol <- max(64L, as.integer(n_sobol))

  model   <- predictions$model
  fit     <- model$fit
  if (is.null(fit)) {
    stop("et_sobol() re-evaluates the model at new parameter and driver ",
         "values, so it needs the brms fit behind the prediction. A ",
         "prediction built by as_et_prediction() carries draws only.")
  }
  if (!is.null(predictions$env_ensemble)) {
    stop("et_sobol() varies the drivers by their env_noise and cannot use an ",
         "env_ensemble. Re-run et_predict() with env_noise and without ",
         "env_ensemble.")
  }
  newdata <- predictions$newdata
  family  <- fit$family

  drivers    <- .model_drivers(fit, newdata)
  pred_names <- .drivers_in_use(drivers, names(predictions$env_noise))
  noise_sds  <- .resolve_env_noise(predictions$env_noise, pred_names, newdata)
  uncertain  <- pred_names[vapply(noise_sds, function(v) any(v != 0, na.rm = TRUE),
                                  logical(1))]
  if (!length(uncertain)) {
    stop("et_sobol() needs a non-zero env_noise: the environmental factor has ",
         "no perturbation scale to vary. Re-run et_predict() with env_noise.")
  }

  # Correlation and distribution of the noise, as et_predict() resolved them.
  cor_mat <- predictions$env_cov
  dist    <- stats::setNames(rep("gaussian", length(pred_names)), pred_names)
  dist[names(predictions$env_dist)] <- unlist(predictions$env_dist)
  L       <- .noise_factor(cor_mat, pred_names)

  # The parameter factor is the linear predictor of the prediction itself, which
  # brms computed with every term of the model (draw s in row s). The driver factor
  # is a shift on top of it; see R/driver_shift.R.
  lp          <- predictions$posterior_linpred
  S           <- nrow(lp)
  n_obs       <- ncol(lp)
  p           <- length(pred_names)
  N           <- n_sobol
  draws_mat   <- .brms_draws_matrix(fit, max_draws = S)
  new_levels  <- .fit_has_ranef(fit) && .newdata_has_new_levels(fit, newdata)
  shift       <- .driver_shift(fit, newdata, uncertain, drivers, draws_mat,
                               new_levels = new_levels)
  disp_draws  <- .dispersion_draws(
    fit, newdata, seq_len(S), draws_mat,
    if (new_levels) list(allow_new_levels = TRUE, sample_new_levels = "gaussian")
  )
  # Means on the scale of the response: n p, not p, for a binomial with n trials.
  trials <- .binomial_trials(fit, newdata, n_obs)

  # Two independent parameter samples (A, B) shared across observations.
  iA <- sample.int(S, N, replace = TRUE)
  iB <- sample.int(S, N, replace = TRUE)

  # Response-scale mean of row i for parameter draws `id` and driver values `x`.
  mu_of <- function(i, id, x) {
    values <- lapply(stats::setNames(uncertain, uncertain), function(v) {
      matrix(x[, v], ncol = 1L)
    })
    eta <- lp[id, i] + shift(id, values, rows = i)
    mu  <- .apply_inv_link(matrix(eta, ncol = 1L), family)
    as.numeric(.apply_trials(mu, trials[i]))
  }

  # N noisy values of every driver at row i. et_predict() has already warned about
  # rows where a distribution cannot be used, so the message is not repeated.
  draw_drivers <- function(i) {
    Z <- matrix(stats::rnorm(N * p), N, p)
    if (!is.null(L)) Z <- Z %*% L
    colnames(Z) <- pred_names
    vapply(uncertain, function(v) {
      suppressMessages(.perturb_predictor(
        rep(as.numeric(newdata[[v]][i]), N), rep(noise_sds[[v]][i], N), Z[, v],
        dist[[v]]))
    }, numeric(N))
  }

  rows <- vector("list", n_obs)
  for (i in seq_len(n_obs)) {
    eA <- draw_drivers(i)
    eB <- draw_drivers(i)

    fA  <- mu_of(i, iA, eA)        # (theta_A, eps_A)
    fB  <- mu_of(i, iB, eB)        # (theta_B, eps_B)
    fCp <- mu_of(i, iB, eA)        # param from B, env from A
    fCe <- mu_of(i, iA, eB)        # param from A, env from B

    # Center the outputs by the grand mean before the estimators. The Saltelli
    # first-order estimator mean(fB * (f_ABi - fA)) is inflated by a large
    # output mean (e.g. a large E[b]); centering is mean-invariant in theory and
    # sharply reduces the Monte Carlo variance in practice.
    f0  <- mean(c(fA, fB))
    fA  <- fA - f0; fB <- fB - f0; fCp <- fCp - f0; fCe <- fCe - f0

    V <- stats::var(c(fA, fB))
    if (!is.finite(V) || V < 1e-12) {
      S_param <- S_env <- ST_param <- ST_env <- interaction <- NA_real_
    } else {
      S_param <- mean(fB * (fCp - fA)) / V             # Saltelli 2010
      S_env   <- mean(fB * (fCe - fA)) / V
      ST_param <- 0.5 * mean((fA - fCp)^2) / V         # Jansen
      ST_env   <- 0.5 * mean((fA - fCe)^2) / V
      interaction <- 1 - S_param - S_env
    }

    rows[[i]] <- data.frame(
      obs_id = i,
      S_param = S_param, S_env = S_env,
      ST_param = ST_param, ST_env = ST_env,
      interaction = interaction,
      var_mu = V,
      residual_var = NA_real_,   # filled below (family variance)
      stringsAsFactors = FALSE
    )
  }

  out <- do.call(rbind, rows)

  # Residual (within-draw family variance), consistent with the additive budget.
  # A latent autocorrelated residual shifts the level the variance is taken at.
  latent   <- predictions$latent_residuals
  mu_draws <- .apply_trials(
    .apply_inv_link(if (is.null(latent)) lp else lp + latent, family), trials)
  out$residual_var <- .family_residual_var(family, mu_draws, disp_draws, trials)

  structure(out, class = c("et_sobol", "data.frame"), n_sobol = N)
}

#' @export
et_sobol.default <- function(predictions, ...) {
  stop("et_sobol() expects an et_prediction object (with non-zero env_noise).")
}

#' @export
print.et_sobol <- function(x, ...) {
  cat("ErrorTracer global (Sobol) sensitivity of the predictive mean\n")
  cat("  Observations :", nrow(x), "\n")
  cat("  Base samples :", attr(x, "n_sobol"), "\n")
  cat(sprintf("  Mean first-order  : param = %.3f   env = %.3f\n",
              mean(x$S_param, na.rm = TRUE), mean(x$S_env, na.rm = TRUE)))
  cat(sprintf("  Mean total-order  : param = %.3f   env = %.3f\n",
              mean(x$ST_param, na.rm = TRUE), mean(x$ST_env, na.rm = TRUE)))
  cat(sprintf("  Mean interaction  : %.3f  (param x env share of mean variance)\n",
              mean(x$interaction, na.rm = TRUE)))
  invisible(x)
}
