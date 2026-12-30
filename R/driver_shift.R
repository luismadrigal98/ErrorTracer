# ******************************************************************************
# What uncertain drivers do to the linear predictor
# ______________________________________________________________________________
# brms computes the linear predictor with every term of the model: group effects,
# smooths, offsets, measurement-error terms. Driver uncertainty is added to it as
# a SHIFT, the change in the linear predictor when the drivers move away from the
# values in newdata. The predictor itself is never rebuilt here. Up to 1.4.3 it
# was, from the intercept and the coefficients named after a column, and every
# other term dropped out of the forecast without a message.
#
# The shift is computed in one of two ways:
#
#   linear     the driver enters the model once, as itself (`x`) or as a lone
#              me(x, se). The shift is the change in x times its coefficient.
#   evaluated  the driver enters anything else: an interaction, I(x^2), a smooth,
#              a random slope, a nonlinear formula. brms evaluates the linear
#              predictor at the moved values and at the given ones IN ONE CALL, so
#              that whatever brms draws afresh per call (the effects of new
#              groups) is the same in both and cancels.

# Every term of the linear predictor and the data variables it reads, one row per
# (term, variable). `kind` is "fixed", "smooth", "special", "gp", "group", "offset",
# "nonlinear" or "category"; terms of other distributional parameters (sigma ~ x)
# have kind "dpar" and the parameter's name as their label. NULL when the formula
# is not one brms can take apart as a single response.
.model_terms <- function(fit) {
  bt <- tryCatch(brms::brmsterms(fit$formula), error = function(e) NULL)
  if (is.null(bt) || inherits(bt, "mvbrmsterms") || is.null(bt$dpars$mu)) {
    return(NULL)
  }
  rows <- function(labels, kind, vars = NULL) {
    do.call(rbind, lapply(labels, function(label) {
      v <- if (is.null(vars)) .term_variables(label) else vars
      if (!length(v)) return(NULL)
      data.frame(variable = v, label = label, kind = kind,
                 stringsAsFactors = FALSE)
    }))
  }
  labels_of <- function(f) {
    if (is.null(f)) character() else attr(stats::terms(f), "term.labels")
  }
  offsets_of <- function(f) {
    if (is.null(f)) return(character())
    at <- attributes(stats::terms(f))
    vapply(as.list(at$variables)[-1L][at$offset], .deparse1, character(1))
  }
  # [[ ]] and not $: a missing "re" would otherwise match "resp".
  of_predictor <- function(b) {
    group <- NULL
    if (NROW(b[["re"]])) {
      group <- do.call(rbind, lapply(seq_len(nrow(b[["re"]])), function(i) {
        rows(paste0("(", .deparse1(b[["re"]]$form[[i]][[2L]]), " | ",
                    b[["re"]]$group[[i]], ")"),
             "group", all.vars(b[["re"]]$form[[i]]))
      }))
    }
    rbind(
      rows(labels_of(b[["fe"]]), "fixed"),   rows(labels_of(b[["sp"]]), "special"),
      rows(labels_of(b[["sm"]]), "smooth"),  rows(labels_of(b[["gp"]]), "gp"),
      rows(labels_of(b[["cs"]]), "category"), group,
      rows(offsets_of(b[["offset"]]), "offset")
    )
  }

  mu  <- bt$dpars$mu
  out <- of_predictor(mu)
  if (inherits(mu, "btnl")) {
    out <- rbind(out, rows("the nonlinear formula", "nonlinear",
                           setdiff(all.vars(mu$formula), names(bt$nlpars))))
    for (b in bt$nlpars) {
      inner <- of_predictor(b)
      if (!is.null(inner)) {
        keep <- inner$kind %in% c("gp", "special")
        inner$kind[!keep] <- "nonlinear"
      }
      out <- rbind(out, inner)
    }
  }
  for (dp in setdiff(names(bt$dpars), "mu")) {
    b    <- bt$dpars[[dp]]
    vars <- if (inherits(b, "btnl")) all.vars(b$formula) else of_predictor(b)$variable
    out  <- rbind(out, rows(dp, "dpar", unique(vars)))
  }
  out
}

.deparse1 <- function(x) paste(deparse(x, width.cutoff = 500L), collapse = " ")

# The variables a term reads as predictors. In me(x, se) and its kin only the first
# argument is one: the others hold the measurement error and the grouping.
.term_variables <- function(label) {
  walk <- function(e) {
    if (is.name(e)) return(as.character(e))
    if (!is.call(e)) return(character())
    f <- e[[1L]]
    if (is.name(f) && as.character(f) %in% c("me", "mi", "mo")) {
      return(all.vars(e[[2L]]))
    }
    unlist(lapply(as.list(e)[-1L], walk))
  }
  unique(as.character(walk(str2lang(label))))
}

# The drivers et_predict() can perturb. `default` are the ones a single number for
# env_noise applies to and the rows of env_cov: numeric predictors, in the order of
# the formula, without offsets (known by construction), me() terms (their error is
# already in the model) and monotonic effects (ordered categories). `allowed` adds
# whatever else the model reads and can be named by the user.
.model_drivers <- function(fit, newdata) {
  terms <- .model_terms(fit)
  if (is.null(terms)) {
    plain <- .brms_pred_names(fit)
    return(list(terms = NULL, default = plain, allowed = plain))
  }
  terms   <- terms[terms$variable %in% names(newdata), , drop = FALSE]
  numeric <- vapply(terms$variable, function(v) {
    is.numeric(newdata[[v]]) && is.null(dim(newdata[[v]]))
  }, logical(1))
  latent  <- terms$variable[grepl("\\b(me|mi|mo)\\(", terms$label)]
  default <- terms$variable[numeric & !terms$kind %in% c("offset", "dpar")]
  list(terms   = terms,
       default = setdiff(unique(default), latent),
       allowed = unique(terms$variable))
}

# The predictors a call to et_predict() works with: the default ones, and any other
# that the user names.
.drivers_in_use <- function(drivers, named) {
  union(drivers$default, intersect(named, drivers$allowed))
}

# How each uncertain driver enters: a list with `coef`, the draws column of its
# coefficient (NA when the model has to be evaluated). Stops, naming the term, where
# neither way of computing the shift would be right.
.driver_route <- function(fit, newdata, uncertain, drivers, draw_names,
                          new_levels = FALSE) {
  terms <- drivers$terms
  if (is.null(terms)) {
    coef <- paste0("b_", uncertain)
    if (!all(coef %in% draw_names)) {
      stop("Driver uncertainty is not available for this kind of model.",
           call. = FALSE)
    }
    return(stats::setNames(coef, uncertain))
  }
  refuse <- function(v, ...) {
    stop("Driver uncertainty on '", v, "' cannot be propagated: ", ...,
         call. = FALSE)
  }

  coef <- vapply(uncertain, function(v) {
    mine <- terms[terms$variable == v, , drop = FALSE]
    if (!is.numeric(newdata[[v]])) {
      refuse(v, "it is not numeric.")
    }
    if (any(mine$kind == "dpar")) {
      refuse(v, "it is also a predictor of ",
             paste(unique(mine$label[mine$kind == "dpar"]), collapse = ", "),
             ", and the budget has no component for uncertainty in the ",
             "dispersion. Leave it out of env_noise / env_ensemble, by naming ",
             "the other drivers.")
    }
    if (any(mine$kind == "gp")) {
      refuse(v, "it enters the Gaussian process ",
             mine$label[mine$kind == "gp"][1L],
             ", which brms draws afresh at every new location.")
    }
    lone <- nrow(mine) == 1L
    if (lone && mine$kind == "fixed" && identical(mine$label, v)) {
      name <- paste0("b_", v)
      return(if (name %in% draw_names) name else NA_character_)
    }
    latent <- grepl("\\b(me|mi|mo)\\(", mine$label)
    if (any(latent)) {
      if (lone && mine$kind == "special" && grepl("^me\\(", mine$label) &&
          is.name(str2lang(mine$label)[[2L]])) {
        # brms names the coefficient after the term without its punctuation.
        bare <- function(x) gsub("[^[:alnum:]]", "", x)
        name <- draw_names[startsWith(draw_names, "bsp_") &
                           bare(sub("^bsp_", "", draw_names)) == bare(mine$label)]
        if (length(name) == 1L) return(name)
      }
      refuse(v, "it enters the term ", mine$label[latent][1L],
             ". Of the terms with latent predictors, only an me() term that ",
             "stands alone is supported.")
    }
    NA_character_
  }, character(1))

  if (anyNA(coef)) {
    v <- uncertain[is.na(coef)][1L]
    if (any(grepl("\\b(me|mi)\\(", terms$label))) {
      refuse(v, "it does not enter as a plain column, and the model also has ",
             "the latent predictor ",
             terms$label[grepl("\\b(me|mi)\\(", terms$label)][1L],
             ", which brms draws afresh for every row.")
    }
    slopes <- terms$kind == "group" & terms$variable %in% uncertain
    if (new_levels && any(slopes)) {
      refuse(terms$variable[slopes][1L], "newdata has groups the fit has not ",
             "seen, and the slope of this driver varies by group in ",
             terms$label[slopes][1L], ".")
    }
  }
  coef
}

# A function that returns the shift for given draws and driver values.
#   draws   row numbers of draws_mat (= draw ids of the fit); may repeat
#   values  named list of [length(draws) x n_obs] matrices of driver values
#   rows    the rows of newdata the columns of `values` stand for
.driver_shift <- function(fit, newdata, uncertain, drivers, draws_mat,
                          new_levels = FALSE) {
  route <- .driver_route(fit, newdata, uncertain, drivers, colnames(draws_mat),
                         new_levels)
  if (!anyNA(route)) {
    return(function(draws, values, rows = seq_len(nrow(newdata))) {
      out <- matrix(0, length(draws), length(rows))
      for (v in names(values)) {
        moved <- sweep(values[[v]], 2L, as.numeric(newdata[[v]][rows]))
        out   <- out + moved * draws_mat[draws, route[[v]]]
      }
      out
    })
  }

  level_args <- if (new_levels) {
    list(allow_new_levels = TRUE, sample_new_levels = "gaussian")
  }
  # Some formulas compute a predictor from all the rows they are given, such as
  # I(x - mean(x)); brms keeps the training values only for scale(x). Stacking rows
  # would then change the model, not only the drivers.
  if (!new_levels && !.rows_are_separate(fit, newdata)) {
    stop("Driver uncertainty cannot be propagated: the formula has a predictor ",
         "that is computed from all rows of newdata, such as I(x - mean(x)). Compute ",
         "it as a column of the data instead.", call. = FALSE)
  }
  function(draws, values, rows = seq_len(nrow(newdata))) {
    given <- newdata[rows, , drop = FALSE]
    n     <- length(rows)
    out   <- matrix(NA_real_, length(draws), n)
    # c draws at c times n rows each give c^2 n values, of which c n are used: large
    # enough to keep the calls few, small enough to keep each one light.
    chunk <- min(1000, max(20, floor(sqrt(1e6 / n))))
    for (s in split(seq_along(draws), ceiling(seq_along(draws) / chunk))) {
      moved <- given[rep(seq_len(n), length(s)), , drop = FALSE]
      for (v in names(values)) {
        moved[[v]] <- as.vector(t(values[[v]][s, , drop = FALSE]))
      }
      ids <- sort(unique(draws[s]))
      eta <- do.call(brms::posterior_linpred, c(
        list(fit, newdata = rbind(given, moved), draw_ids = ids,
             incl_autocor = FALSE), level_args))
      at    <- match(draws[s], ids)
      block <- matrix(n + seq_len(n * length(s)), length(s), n, byrow = TRUE)
      out[s, ] <- eta[cbind(rep(at, n), as.vector(block))] -
        eta[at, seq_len(n), drop = FALSE]
    }
    out
  }
}

# Whether brms gives a row the same linear predictor whatever rows come with it.
.rows_are_separate <- function(fit, newdata) {
  eta <- function(d) {
    brms::posterior_linpred(fit, newdata = d, draw_ids = 1L,
                            incl_autocor = FALSE)
  }
  alone    <- eta(newdata[1L, , drop = FALSE])
  together <- eta(newdata[c(1L, seq_len(nrow(newdata))), , drop = FALSE])
  isTRUE(all.equal(alone[1L], together[1L], tolerance = 1e-6))
}

# Cholesky factor that correlates standard normals over the drivers, or NULL when they
# are independent.
.noise_factor <- function(cor_mat, drivers) {
  if (is.null(cor_mat)) return(NULL)
  R_sub <- cor_mat[drivers, drivers, drop = FALSE]
  if (isTRUE(all.equal(R_sub, diag(length(drivers)), check.attributes = FALSE))) {
    return(NULL)
  }
  tryCatch(chol(R_sub), error = function(e) {
    .et_warn("Cholesky of env_cov failed (", e$message,
             "); falling back to independent noise.")
    NULL
  })
}

# Linear predictor under driver noise.
# lp          : [n_perturb x n_obs] linear predictor at the given driver values
# shift       : function from .driver_shift()
# noise_sds   : named list; per-observation noise SD of each driver
# cor_mat     : correlation matrix over the drivers, or NULL
# dist_spec   : named character vector (driver -> distribution), or NULL
# n_env_draws : perturbations averaged per posterior draw
.compute_lp_perturbed <- function(lp, newdata, noise_sds, shift, cor_mat = NULL,
                                  dist_spec = NULL, n_env_draws = 1L) {
  drivers   <- names(noise_sds)
  p         <- length(drivers)
  n_obs     <- nrow(newdata)
  uncertain <- drivers[vapply(noise_sds, function(v) any(v != 0, na.rm = TRUE),
                              logical(1))]
  if (!length(uncertain)) return(lp)

  dist <- stats::setNames(rep("gaussian", p), drivers)
  dist[names(dist_spec)] <- unlist(dist_spec)

  L <- .noise_factor(cor_mat, drivers)

  # A block of draws at a time, to bound the memory. Within it the normals are laid
  # out as (observation, driver, repeat, draw), noise-free drivers included.
  size <- max(1L, floor(5e6 / (n_obs * p * n_env_draws)))
  for (s in split(seq_len(nrow(lp)), ceiling(seq_len(nrow(lp)) / size))) {
    Z <- array(stats::rnorm(n_obs * p * n_env_draws * length(s)),
               c(n_obs, p, n_env_draws, length(s)))
    Z <- matrix(aperm(Z, c(1L, 3L, 4L, 2L)), ncol = p)
    if (!is.null(L)) Z <- Z %*% L
    colnames(Z) <- drivers
    copies <- n_env_draws * length(s)
    moved  <- lapply(stats::setNames(uncertain, uncertain), function(v) {
      array(.perturb_predictor(
        x      = rep(as.numeric(newdata[[v]]), copies),
        sigma  = rep(noise_sds[[v]], copies),
        Z_std  = Z[, v],
        dist   = dist[[v]],
        copies = copies
      ), c(n_obs, n_env_draws, length(s)))
    })
    total <- 0
    for (j in seq_len(n_env_draws)) {
      total <- total + shift(s, lapply(moved, function(m) {
        t(matrix(m[, j, ], nrow = n_obs))
      }))
    }
    lp[s, ] <- lp[s, , drop = FALSE] + total / n_env_draws
  }
  lp
}

# Linear predictor under a pathwise driver ensemble (T2). Instead of independent
# noise per observation, each posterior draw is paired with a whole covariate
# TRAJECTORY from a user-supplied ensemble (e.g. CMIP members or resampled
# climatology). A trajectory is temporally coherent, so a warm scenario stays warm
# across the horizon, and ensembles fan out with lead time: the driver variance
# ACCUMULATES with lead time. Drivers outside the ensemble keep their newdata values.
#
# env_ensemble : named list; env_ensemble[[p]] is an [M x H] matrix of scenario
#                trajectories for driver p
# scenario_ids : the scenario paired with each draw
.compute_lp_ensemble <- function(lp, env_ensemble, scenario_ids, shift) {
  lp + shift(seq_len(nrow(lp)), lapply(env_ensemble, function(m) {
    m[scenario_ids, , drop = FALSE]
  }))
}
