# Build the block design, tune the penalties, fit the model and locate changes.
# The wrappers below share the same three quantiles and block definitions.

.bbq_tau_levels <- c(0.25, 0.50, 0.75)

# Cross-validation tunes the spike standard deviation for spike-and-slab
# priors and the gamma rate for LASSO priors.
.bbq_shrinkage_arg <- function(prior) {
  if (prior %in% c("spike_slab", "spike_slab_lasso")) "spike_sd" else "lambda_lasso2_b"
}

.bbq_shrinkage_grid <- function(prior) {
  if (prior %in% c("spike_slab", "spike_slab_lasso")) c(0.10, 0.15, 0.25, 0.40)
  else c(0.01, 0.05, 0.10, 0.50, 1.00)
}

#' Design shift matrix for BBQ
#'
#' After the first \code{w} observations, each block has a column in the
#' design matrix. The matrix has \eqn{r = \lceil (T - w)/l \rceil} columns.
#' See \code{\link{getSustainedShift}} and \code{\link{getIsolatedShift}}.
#'
#' @param n Number of observations \eqn{T}.
#' @param l Block length.
#' @param w Warm-up (reference) period.
#' @param pattern \code{"sustained"} (default) or \code{"isolated"}.
#' @return The \code{n x r} design matrix \code{H}.
#' @examples
#' H <- bbqDesign(365, l = 30, w = 30)
#' dim(H)
#' @export
bbqDesign <- function(n, l, w, pattern = c("sustained", "isolated")) {
  pattern <- match.arg(pattern)
  if (pattern == "sustained") getSustainedShift(n, l, w) else getIsolatedShift(n, l, w)
}

#' Cross-validation for BBQ hyperparameters
#'
#' Split the series into odd and even observations, preserving time order
#' within each fold. Rank settings by the negative score log-likelihood on
#' held-out observations. Each setting pairs an interquantile weight with a
#' shrinkage value for the chosen prior. The non-crossing weight stays fixed.
#' Calls \code{\link{cv_copss_grid}} with \code{loss = "score"} at
#' \eqn{\tau = (0.25, 0.50, 0.75)}.
#'
#' @param y Numeric series.
#' @param l Block length.
#' @param w Warm-up period.
#' @param prior Prior on the block shift coefficients.
#' @param pattern \code{"sustained"} or \code{"isolated"} (see \code{\link{bbqDesign}}).
#' @param lambda_iq Grid of interquantile weights \eqn{\lambda_{iq}}.
#'   Passed to \code{getModel} as \code{lambda_iq2 = lambda_iq^2}, since
#'   \code{getModel} applies the square root of \code{lambda_iq2}.
#' @param shrinkage Candidate shrinkage values. Use \code{NULL} for the default
#'   grid for the chosen prior. The values set the spike standard deviation
#'   for spike-and-slab priors and the gamma rate for LASSO priors.
#' @param lambda_nc Weight \eqn{\lambda_{nc}} for the non-crossing penalty.
#' @param seed Random seed.
#' @param verbose Print progress.
#' @param ar1 Use independent errors by default. Set \code{TRUE} to fit
#'   an AR(1) error model with one coefficient \eqn{\phi_q} per quantile
#'   (see \code{\link{getModel}}).
#' @param prior_phi Prior on \eqn{\varphi_q} when \code{ar1 = TRUE}: \code{"adaptive_lasso"}
#'   (default; Leng, Tran and Nott 2014, one rate per quantile level) or \code{"uniform"}
#'   (\eqn{\phi_q \sim} Uniform(-1, 1), as in Chen et al. 2026).
#' @param Q_identity Use the quantile kernel \eqn{Q} by default. Set
#'   \code{TRUE} to use the identity matrix.
#' @param spike_sd,slab_sd Standard deviations of the spike and slab components.
#'   The defaults are 0.1 for the spike and 2 for the slab.
#' @param slab_pi_a,slab_pi_b Shape parameters \eqn{a_\pi, b_\pi} of the Beta prior on
#'   the mixing weight \eqn{\pi_{slab}}. Defaults 1 and 1.
#' @param lambda_lasso2_a,lambda_lasso2_b Shape and rate of the gamma prior on \eqn{\lambda^2}
#'   for LASSO priors. The defaults are 1 and 0.05.
#' @param lambda_phi2_a,lambda_phi2_b Shape \eqn{a_{\lambda_\varphi}} and rate
#'   \eqn{b_{\lambda_\varphi}} of the Gamma hyperprior on \eqn{\lambda_{\varphi,q}^2}
#'   (\code{ar1 = TRUE}, \code{prior_phi = "adaptive_lasso"}). Defaults 1 and 0.05.
#'   The prior-specific hyperparameter tuned by \code{shrinkage} (\code{spike_sd} for
#'   the spike-type priors, \code{lambda_lasso2_b} for the LASSO-type priors) takes its
#'   values from the grid; the others are held at the values given here.
#' @param X,offset,alpha,eps_w,c_sigma,base_scale,bw_pilot,beta0_loc,beta0_scale,beta_sd,adaptive_iq,iq_em_max_iter,iq_em_step,adaptive_beta,lambda_beta2_a,lambda_beta2_b,lambda_beta2_fixed,adaptive_gamma,lambda_lasso2_fixed,log_flag,jittering,map_init,map_init_values,map_tol_obj,map_tol_grad,map_tol_rel_grad,map_tol_param,map_tol_rel_obj,map_iter,map_history_size,prior_beta,beta_spike_sd,beta_slab_sd,beta_slab_pi_a,beta_slab_pi_b,iq_smooth,iq_em_lp_tol,iq_em_warm_jitter,iq_em_estep,iq_em_inner_iter
#'   Passed unchanged to every \code{\link{getModel}} fit, with \code{getModel}'s
#'   defaults; see \code{\link{getModel}} for each. Every \code{getModel} argument is
#'   an argument here except those set from this function's own arguments:
#'   \code{y}, \code{w}, \code{seed}, \code{verbose}, \code{lambda_nc}; \code{taus}
#'   (the three levels 0.25, 0.50, 0.75); \code{H} (from \code{l}, \code{w},
#'   \code{pattern}); \code{lambda_iq2} (\code{lambda_iq^2}); \code{prior_gamma}
#'   (\code{prior}); and the tuning-fit settings that \code{\link{cv_copss_grid}} fixes
#'   (\code{fit_method = "map"}, \code{map_hessian}, \code{laplace_n_samples}).
#' @param ar1_lag How the AR(1) lag is formed in the cross-validation folds; passed to
#'   \code{\link{cv_copss_grid}} (\code{"previous_fold_row"}, the default, or \code{"previous_day"}).
#' @param cv_Q_identity Logical or \code{NULL} (default): the \eqn{Q} used to score the
#'   held-out NUSL in the cross-validation; \code{NULL} = the fit's \code{Q_identity}. See
#'   \code{\link{cv_copss_grid}}.
#' @return The \code{cv_copss_grid} data frame sorted by validation loss (row 1
#'   is the selected configuration), with a \code{lambda_iq} column added and
#'   attributes \code{prior}, \code{shrinkage_arg}, \code{pattern}, \code{l}, \code{w},
#'   \code{fixed_arguments}.
#' @export
bbqTune <- function(y, l, w, prior = c("spike_slab", "spike_slab_lasso", "lasso", "group_lasso",
                             "het_group_lasso", "adaptive_lasso"),
                    pattern = c("sustained", "isolated"),
                    lambda_iq = c(0, 1, 10, 100, 1000), shrinkage = NULL,
                    lambda_nc = 50, seed = 1, verbose = FALSE,
                    X = NULL, offset = NULL, alpha = 0.75, eps_w = 1e-06, c_sigma = 1,
                    base_scale = NULL, bw_pilot = c("v_lag", "lag", "post_lasso"), beta0_loc = NULL,
                    beta0_scale = NULL, beta_sd = 1,
                    adaptive_iq = FALSE, iq_em_max_iter = 60,
                    iq_em_step = c("fixedpoint", "recursion"), adaptive_beta = TRUE,
                    lambda_beta2_a = 1, lambda_beta2_b = 0.05, lambda_beta2_fixed = 1,
                    adaptive_gamma = TRUE, lambda_lasso2_a = 1, lambda_lasso2_b = 0.05,
                    lambda_lasso2_fixed = 1, log_flag = 0, jittering = 0,
                    map_init = c("pilot", "prior_center", "random"),
                    map_init_values = NULL, map_tol_obj = 1e-12, map_tol_grad = 1e-08,
                    map_tol_rel_grad = 100, map_tol_param = 1e-08, map_tol_rel_obj = 100,
                    map_iter = 10000, map_history_size = 25,
                    prior_beta = c("normal", "lasso", "spike_slab", "group_lasso", "het_group_lasso", "adaptive_lasso"),
                    beta_spike_sd = 0.1, beta_slab_sd = 2, beta_slab_pi_a = 1,
                    beta_slab_pi_b = 1, spike_sd = 0.1, slab_sd = 2, slab_pi_a = 1,
                    slab_pi_b = 1, iq_smooth = 1e-04, iq_em_lp_tol = 0.01,
                    iq_em_warm_jitter = c(0.01, 0.02, 0.05),
                    iq_em_estep = c("closed", "draws"), iq_em_inner_iter = NULL,
                    ar1 = FALSE, lambda_phi2_a = 1, lambda_phi2_b = 0.05,
                    Q_identity = FALSE, prior_phi = c("adaptive_lasso", "uniform"),
                    ar1_lag = c("previous_fold_row", "previous_day"), cv_Q_identity = NULL) {
  prior <- match.arg(prior)
  pattern <- match.arg(pattern)
  iq_em_step <- match.arg(iq_em_step)
  map_init <- match.arg(map_init)
  prior_beta <- match.arg(prior_beta)
  iq_em_estep <- match.arg(iq_em_estep)
  prior_phi <- match.arg(prior_phi)
  bw_pilot <- match.arg(bw_pilot)
  hp <- .bbq_shrinkage_arg(prior)
  if (is.null(shrinkage)) shrinkage <- .bbq_shrinkage_grid(prior)
  H <- bbqDesign(length(y), l, w, pattern)
  grid <- expand.grid(lambda_nc = lambda_nc, shrinkage = shrinkage,
                      lambda_iq2 = lambda_iq^2)
  names(grid)[names(grid) == "shrinkage"] <- hp
  # Every getModel() argument held fixed during tuning (X goes to cv_copss_grid's own
  # X argument; the tuned hyperparameter comes from the grid).
  fixed <- list(
    offset = offset, alpha = alpha, eps_w = eps_w, c_sigma = c_sigma,
    base_scale = base_scale, bw_pilot = bw_pilot, beta0_loc = beta0_loc, beta0_scale = beta0_scale,
    beta_sd = beta_sd, adaptive_iq = adaptive_iq, iq_em_max_iter = iq_em_max_iter,
    iq_em_step = iq_em_step, adaptive_beta = adaptive_beta,
    lambda_beta2_a = lambda_beta2_a, lambda_beta2_b = lambda_beta2_b,
    lambda_beta2_fixed = lambda_beta2_fixed, adaptive_gamma = adaptive_gamma,
    lambda_lasso2_a = lambda_lasso2_a, lambda_lasso2_b = lambda_lasso2_b,
    lambda_lasso2_fixed = lambda_lasso2_fixed, log_flag = log_flag, jittering = jittering,
    map_init = map_init, map_init_values = map_init_values, map_tol_obj = map_tol_obj,
    map_tol_grad = map_tol_grad, map_tol_rel_grad = map_tol_rel_grad,
    map_tol_param = map_tol_param, map_tol_rel_obj = map_tol_rel_obj, map_iter = map_iter,
    map_history_size = map_history_size, prior_beta = prior_beta,
    beta_spike_sd = beta_spike_sd, beta_slab_sd = beta_slab_sd,
    beta_slab_pi_a = beta_slab_pi_a, beta_slab_pi_b = beta_slab_pi_b, spike_sd = spike_sd,
    slab_sd = slab_sd, slab_pi_a = slab_pi_a, slab_pi_b = slab_pi_b, iq_smooth = iq_smooth,
    iq_em_lp_tol = iq_em_lp_tol, iq_em_warm_jitter = iq_em_warm_jitter,
    iq_em_estep = iq_em_estep, iq_em_inner_iter = iq_em_inner_iter, ar1 = ar1,
    lambda_phi2_a = lambda_phi2_a, lambda_phi2_b = lambda_phi2_b, Q_identity = Q_identity,
    prior_phi = prior_phi)
  fixed[[hp]] <- NULL
  cv <- cv_copss_grid(y, .bbq_tau_levels, H = H, X = X, w = w, grid = grid,
                      base_args = c(list(prior_gamma = prior), fixed),
                      loss = "score", seed = seed, verbose = verbose,
                      ar1_lag = match.arg(ar1_lag), cv_Q_identity = cv_Q_identity)
  map_par <- attr(cv, "map_par")
  cv$lambda_iq <- sqrt(cv$lambda_iq2)
  attr(cv, "map_par") <- map_par
  attr(cv, "prior") <- prior
  attr(cv, "shrinkage_arg") <- hp
  attr(cv, "pattern") <- pattern
  attr(cv, "l") <- l
  attr(cv, "w") <- w
  attr(cv, "fixed_arguments") <- c(list(X = X), fixed)
  cv
}

#' Fit the BBQ model
#'
#' By default, maximize the penalized log posterior at
#' \eqn{\tau = (0.25, 0.50, 0.75)} starting from the \code{rq.fit.lasso} fit.
#' The model uses Laplace draws when the negative Hessian is positive definite.
#' For indefinite curvature after the Richardson retry, the default fit
#' uses adaptive NUTS for posterior draws and retains the MAP point estimates.
#' See \code{\link{getModel}} for the returned draw source and diagnostics.
#'
#' @inheritParams bbqTune
#' @param verbose Passed to \code{\link{getModel}}.
#' @param ar1_prev Passed to \code{\link{getModel}} (default \code{NULL}: the fitted
#'   series is consecutive days).
#' @param fit_method,map_hessian,chains,iter,warmup,control Passed to
#'   \code{\link{getModel}}. The defaults (\code{fit_method = "map"},
#'   \code{map_hessian = TRUE}) normally give Laplace draws.
#'   If curvature remains indefinite after Richardson extrapolation,
#'   NUTS starts at the fitted MAP using the existing \code{chains}, \code{iter},
#'   \code{warmup} and \code{control}. The retained count is
#'   \code{chains * (iter - warmup)}. Check \code{map$nuts} for diagnostics.
#' @param lambda_iq Interquantile weight \eqn{\lambda_{iq}} (scalar).
#' @param shrinkage Optional (default \code{NULL}). The prior-specific hyperparameter
#'   tuned by \code{\link{bbqTune}}, given as one scalar: it sets \code{spike_sd} for
#'   the spike-type priors and \code{lambda_lasso2_b} for the LASSO-type priors. It is
#'   an error to give it together with a different value of that argument.
#' @param n_draws Number of Laplace draws (default 20000). The detection
#'   step uses these draws to estimate the covariance of the block shifts.
#'   Using fewer draws can make this estimate less precise.
#' @return The \code{getModel} fit, with the design matrix in \code{$H}.
#' @export
bbqFit <- function(y, l, w, prior = c("spike_slab", "spike_slab_lasso", "lasso", "group_lasso",
                             "het_group_lasso", "adaptive_lasso"),
                   pattern = c("sustained", "isolated"),
                   lambda_iq, shrinkage = NULL, lambda_nc = 50,
                   n_draws = 20000, seed = 1, verbose = FALSE,
                   X = NULL, offset = NULL, alpha = 0.75, eps_w = 1e-06, c_sigma = 1,
                   base_scale = NULL, bw_pilot = c("v_lag", "lag", "post_lasso"), beta0_loc = NULL,
                    beta0_scale = NULL, beta_sd = 1,
                   adaptive_iq = FALSE, iq_em_max_iter = 60,
                   iq_em_step = c("fixedpoint", "recursion"), adaptive_beta = TRUE,
                   lambda_beta2_a = 1, lambda_beta2_b = 0.05, lambda_beta2_fixed = 1,
                   adaptive_gamma = TRUE, lambda_lasso2_a = 1, lambda_lasso2_b = 0.05,
                   lambda_lasso2_fixed = 1, log_flag = 0, jittering = 0,
                   map_init = c("pilot", "prior_center", "random"), map_init_values = NULL,
                   map_tol_obj = 1e-12, map_tol_grad = 1e-08, map_tol_rel_grad = 100,
                   map_tol_param = 1e-08, map_tol_rel_obj = 100, map_iter = 10000,
                   map_history_size = 25,
                   prior_beta = c("normal", "lasso", "spike_slab", "group_lasso", "het_group_lasso", "adaptive_lasso"),
                   beta_spike_sd = 0.1, beta_slab_sd = 2, beta_slab_pi_a = 1,
                   beta_slab_pi_b = 1, spike_sd = 0.1, slab_sd = 2, slab_pi_a = 1,
                   slab_pi_b = 1, iq_smooth = 1e-04, iq_em_lp_tol = 0.01,
                   iq_em_warm_jitter = c(0.01, 0.02, 0.05),
                   iq_em_estep = c("closed", "draws"), iq_em_inner_iter = NULL,
                   ar1 = FALSE, lambda_phi2_a = 1, lambda_phi2_b = 0.05,
                   Q_identity = FALSE, prior_phi = c("adaptive_lasso", "uniform"),
                   fit_method = c("map", "mcmc", "map_mcmc"), map_hessian = TRUE,
                   chains = 1, iter = 1500, warmup = 500, control = list(adapt_delta = 0.99),
                   ar1_prev = NULL) {
  prior <- match.arg(prior)
  pattern <- match.arg(pattern)
  iq_em_step <- match.arg(iq_em_step)
  map_init <- match.arg(map_init)
  prior_beta <- match.arg(prior_beta)
  iq_em_estep <- match.arg(iq_em_estep)
  prior_phi <- match.arg(prior_phi)
  bw_pilot <- match.arg(bw_pilot)
  fit_method <- match.arg(fit_method)
  if (!is.null(shrinkage)) {
    hp <- .bbq_shrinkage_arg(prior)
    cur <- if (hp == "spike_sd") spike_sd else lambda_lasso2_b
    given <- !eval(call("missing", as.name(hp)))
    if (given && !isTRUE(all.equal(cur, shrinkage)))
      stop("`shrinkage` (", shrinkage, ") and `", hp, "` (", cur,
           ") set the same hyperparameter to different values; give only one.")
    if (hp == "spike_sd") spike_sd <- shrinkage else lambda_lasso2_b <- shrinkage
  }
  H <- bbqDesign(length(y), l, w, pattern)
  getModel(y = y, taus = .bbq_tau_levels, H = H, w = w,
           lambda_nc = lambda_nc, lambda_iq2 = lambda_iq^2, prior_gamma = prior,
           laplace_n_samples = n_draws, seed = seed, verbose = verbose,
           X = X, offset = offset, alpha = alpha, eps_w = eps_w, c_sigma = c_sigma,
           base_scale = base_scale, bw_pilot = bw_pilot, beta0_loc = beta0_loc, beta0_scale = beta0_scale,
           beta_sd = beta_sd, adaptive_iq = adaptive_iq, iq_em_max_iter = iq_em_max_iter,
           iq_em_step = iq_em_step, adaptive_beta = adaptive_beta,
           lambda_beta2_a = lambda_beta2_a, lambda_beta2_b = lambda_beta2_b,
           lambda_beta2_fixed = lambda_beta2_fixed, adaptive_gamma = adaptive_gamma,
           lambda_lasso2_a = lambda_lasso2_a, lambda_lasso2_b = lambda_lasso2_b,
           lambda_lasso2_fixed = lambda_lasso2_fixed, log_flag = log_flag,
           jittering = jittering, map_init = map_init, map_init_values = map_init_values,
           map_tol_obj = map_tol_obj, map_tol_grad = map_tol_grad,
           map_tol_rel_grad = map_tol_rel_grad, map_tol_param = map_tol_param,
           map_tol_rel_obj = map_tol_rel_obj, map_iter = map_iter,
           map_history_size = map_history_size, prior_beta = prior_beta,
           beta_spike_sd = beta_spike_sd, beta_slab_sd = beta_slab_sd,
           beta_slab_pi_a = beta_slab_pi_a, beta_slab_pi_b = beta_slab_pi_b,
           spike_sd = spike_sd, slab_sd = slab_sd, slab_pi_a = slab_pi_a,
           slab_pi_b = slab_pi_b, iq_smooth = iq_smooth, iq_em_lp_tol = iq_em_lp_tol,
           iq_em_warm_jitter = iq_em_warm_jitter, iq_em_estep = iq_em_estep,
           iq_em_inner_iter = iq_em_inner_iter, ar1 = ar1, lambda_phi2_a = lambda_phi2_a,
           lambda_phi2_b = lambda_phi2_b, Q_identity = Q_identity, prior_phi = prior_phi,
           fit_method = fit_method, map_hessian = map_hessian, chains = chains,
           iter = iter, warmup = warmup, control = control, ar1_prev = ar1_prev)
}

#' BBQ change-point detection
#'
#' Decorrelate the estimated block shifts and test each block for changes
#' in the fitted quantiles and in the median and interquartile range (QSS).
#' By default, the union-intersection test flags a block when its largest
#' absolute standardized shift exceeds the block threshold. The score
#' criterion estimates the change time within each flagged block.
#' Calls \code{\link{detectChangepoints_gamma}} with
#' \code{basis = c("quantile", "qss")}, \code{statistic = "ui"} and
#' \code{adjust = "raw"}.
#'
#' @param fit A fit from \code{\link{bbqFit}}.
#' @param l Block length.
#' @param w Warm-up period.
#' @param y The series (defaults to \code{fit$y}).
#' @param FAP0 Nominal false alarm probability.
#' @param signal_position How the change-point is placed within each OOC block:
#'   \code{"score"} (default), \code{"first"}, \code{"last"},
#'   \code{"middle"}, \code{"max_deviation"} or \code{"pinball"}; see
#'   \code{\link{detectChangepoints_gamma}}. It does not change which blocks or
#'   cells are flagged.
#' @param statistic Use \code{"ui"} (default) for the block union-intersection test.
#'   \code{c("ui", "marginal_ci")} also returns, in \code{$marginal_ci}, the rule of
#'   Chen et al. (2026): each \eqn{\gamma_{q,j}} is flagged when its central
#'   \eqn{1 - FAP_0} posterior interval excludes 0.
#' @return The \code{detectChangepoints_gamma} result. The OOC blocks are
#'   \code{$tests$quantile$ui$raw} and \code{$tests$qss$ui$raw}, the cell
#'   signals \code{$tests[[basis]]$ui$cells$raw}, and the localized change
#'   points \code{$detected_blocks$signal_obs}.
#' @export
bbqDetect <- function(fit, l, w, y = fit$y, FAP0 = 0.05,
                      signal_position = c("score", "first", "last", "middle",
                                          "max_deviation", "pinball"),
                      statistic = "ui") {
  signal_position <- match.arg(signal_position)
  statistic <- match.arg(statistic, c("ui", "marginal_ci"), several.ok = TRUE)
  detectChangepoints_gamma(fit, .bbq_tau_levels, l = l, w = w, y = y,
                           signal_position = signal_position, alpha = FAP0,
                           basis = c("quantile", "qss"), statistic = statistic,
                           adjust = "raw")
}

#' BBQ procedure: tuning, final fit and detection
#'
#' Use \code{\link{bbqTune}} to choose penalty settings, fit the full series
#' with \code{\link{bbqFit}}, then locate changes with \code{\link{bbqDetect}}.
#'
#' @inheritParams bbqTune
#' @inheritParams bbqFit
#' @inheritParams bbqDetect
#' @return A list with \code{cv} (the tuning table), \code{fit}, \code{detection},
#'   and \code{settings} (prior, pattern, l, w, selected \code{lambda_iq} and
#'   shrinkage, \code{lambda_nc}, \code{FAP0}).
#' @examples
#' \donttest{
#' # AR(1) series, phi = 0.5, location shift of 1 from observation 151
#' set.seed(1)
#' e <- rnorm(180); e[151:180] <- e[151:180] + 1
#' y <- as.numeric(stats::filter(e, 0.5, method = "recursive"))
#' fit <- bbqFit(y, l = 30, w = 30, prior = "spike_slab_lasso",
#'               lambda_iq = 10, shrinkage = 0.1)
#' det <- bbqDetect(fit, l = 30, w = 30)
#' det$tests$qss$ui$raw
#' }
#' @export
bbq <- function(y, l, w, prior = c("spike_slab", "spike_slab_lasso", "lasso", "group_lasso",
                             "het_group_lasso", "adaptive_lasso"),
                pattern = c("sustained", "isolated"),
                lambda_iq = c(0, 1, 10, 100, 1000), shrinkage = NULL,
                lambda_nc = 50, FAP0 = 0.05, n_draws = 20000, seed = 1,
                verbose = FALSE,
                signal_position = c("score", "first", "last", "middle",
                                    "max_deviation", "pinball"),
                statistic = "ui",
                X = NULL, offset = NULL, alpha = 0.75, eps_w = 1e-06, c_sigma = 1,
                base_scale = NULL, bw_pilot = c("v_lag", "lag", "post_lasso"), beta0_loc = NULL,
                    beta0_scale = NULL, beta_sd = 1,
                adaptive_iq = FALSE, iq_em_max_iter = 60,
                iq_em_step = c("fixedpoint", "recursion"), adaptive_beta = TRUE,
                lambda_beta2_a = 1, lambda_beta2_b = 0.05, lambda_beta2_fixed = 1,
                adaptive_gamma = TRUE, lambda_lasso2_a = 1, lambda_lasso2_b = 0.05,
                lambda_lasso2_fixed = 1, log_flag = 0, jittering = 0,
                map_init = c("pilot", "prior_center", "random"), map_init_values = NULL,
                map_tol_obj = 1e-12, map_tol_grad = 1e-08, map_tol_rel_grad = 100,
                map_tol_param = 1e-08, map_tol_rel_obj = 100, map_iter = 10000,
                map_history_size = 25,
                prior_beta = c("normal", "lasso", "spike_slab", "group_lasso", "het_group_lasso", "adaptive_lasso"),
                beta_spike_sd = 0.1, beta_slab_sd = 2, beta_slab_pi_a = 1,
                beta_slab_pi_b = 1, spike_sd = 0.1, slab_sd = 2, slab_pi_a = 1,
                slab_pi_b = 1, iq_smooth = 1e-04, iq_em_lp_tol = 0.01,
                iq_em_warm_jitter = c(0.01, 0.02, 0.05),
                iq_em_estep = c("closed", "draws"), iq_em_inner_iter = NULL, ar1 = FALSE,
                lambda_phi2_a = 1, lambda_phi2_b = 0.05, Q_identity = FALSE,
                prior_phi = c("adaptive_lasso", "uniform"),
                fit_method = c("map", "mcmc", "map_mcmc"), map_hessian = TRUE, chains = 1,
                iter = 1500, warmup = 500, control = list(adapt_delta = 0.99),
                ar1_prev = NULL, ar1_lag = c("previous_fold_row", "previous_day"),
                cv_Q_identity = NULL) {
  prior <- match.arg(prior)
  pattern <- match.arg(pattern)
  signal_position <- match.arg(signal_position)
  iq_em_step <- match.arg(iq_em_step)
  map_init <- match.arg(map_init)
  prior_beta <- match.arg(prior_beta)
  iq_em_estep <- match.arg(iq_em_estep)
  prior_phi <- match.arg(prior_phi)
  bw_pilot <- match.arg(bw_pilot)
  fit_method <- match.arg(fit_method)
  cv <- bbqTune(y = y, l = l, w = w, prior = prior, pattern = pattern,
                lambda_iq = lambda_iq, shrinkage = shrinkage, lambda_nc = lambda_nc,
                seed = seed, verbose = verbose,
                X = X, offset = offset, alpha = alpha, eps_w = eps_w, c_sigma = c_sigma,
                base_scale = base_scale, bw_pilot = bw_pilot, beta0_loc = beta0_loc, beta0_scale = beta0_scale,
                beta_sd = beta_sd, adaptive_iq = adaptive_iq,
                iq_em_max_iter = iq_em_max_iter, iq_em_step = iq_em_step,
                adaptive_beta = adaptive_beta, lambda_beta2_a = lambda_beta2_a,
                lambda_beta2_b = lambda_beta2_b, lambda_beta2_fixed = lambda_beta2_fixed,
                adaptive_gamma = adaptive_gamma, lambda_lasso2_a = lambda_lasso2_a,
                lambda_lasso2_b = lambda_lasso2_b,
                lambda_lasso2_fixed = lambda_lasso2_fixed, log_flag = log_flag,
                jittering = jittering, map_init = map_init,
                map_init_values = map_init_values, map_tol_obj = map_tol_obj,
                map_tol_grad = map_tol_grad, map_tol_rel_grad = map_tol_rel_grad,
                map_tol_param = map_tol_param, map_tol_rel_obj = map_tol_rel_obj,
                map_iter = map_iter, map_history_size = map_history_size,
                prior_beta = prior_beta, beta_spike_sd = beta_spike_sd,
                beta_slab_sd = beta_slab_sd, beta_slab_pi_a = beta_slab_pi_a,
                beta_slab_pi_b = beta_slab_pi_b, spike_sd = spike_sd, slab_sd = slab_sd,
                slab_pi_a = slab_pi_a, slab_pi_b = slab_pi_b, iq_smooth = iq_smooth,
                iq_em_lp_tol = iq_em_lp_tol, iq_em_warm_jitter = iq_em_warm_jitter,
                iq_em_estep = iq_em_estep, iq_em_inner_iter = iq_em_inner_iter, ar1 = ar1,
                lambda_phi2_a = lambda_phi2_a, lambda_phi2_b = lambda_phi2_b,
                Q_identity = Q_identity, prior_phi = prior_phi, ar1_lag = ar1_lag,
                cv_Q_identity = cv_Q_identity)
  hp <- attr(cv, "shrinkage_arg")
  best <- cv[1, ]
  # the CV winner replaces the tuned hyperparameter
  if (hp == "spike_sd") spike_sd <- best[[hp]] else lambda_lasso2_b <- best[[hp]]
  fit <- bbqFit(y = y, l = l, w = w, prior = prior, pattern = pattern,
                lambda_iq = best$lambda_iq, shrinkage = NULL, lambda_nc = lambda_nc,
                n_draws = n_draws, seed = seed, verbose = verbose,
                X = X, offset = offset, alpha = alpha, eps_w = eps_w, c_sigma = c_sigma,
                base_scale = base_scale, bw_pilot = bw_pilot, beta0_loc = beta0_loc, beta0_scale = beta0_scale,
                beta_sd = beta_sd, adaptive_iq = adaptive_iq,
                iq_em_max_iter = iq_em_max_iter, iq_em_step = iq_em_step,
                adaptive_beta = adaptive_beta, lambda_beta2_a = lambda_beta2_a,
                lambda_beta2_b = lambda_beta2_b, lambda_beta2_fixed = lambda_beta2_fixed,
                adaptive_gamma = adaptive_gamma, lambda_lasso2_a = lambda_lasso2_a,
                lambda_lasso2_b = lambda_lasso2_b,
                lambda_lasso2_fixed = lambda_lasso2_fixed, log_flag = log_flag,
                jittering = jittering, map_init = map_init,
                map_init_values = map_init_values, map_tol_obj = map_tol_obj,
                map_tol_grad = map_tol_grad, map_tol_rel_grad = map_tol_rel_grad,
                map_tol_param = map_tol_param, map_tol_rel_obj = map_tol_rel_obj,
                map_iter = map_iter, map_history_size = map_history_size,
                prior_beta = prior_beta, beta_spike_sd = beta_spike_sd,
                beta_slab_sd = beta_slab_sd, beta_slab_pi_a = beta_slab_pi_a,
                beta_slab_pi_b = beta_slab_pi_b, spike_sd = spike_sd, slab_sd = slab_sd,
                slab_pi_a = slab_pi_a, slab_pi_b = slab_pi_b, iq_smooth = iq_smooth,
                iq_em_lp_tol = iq_em_lp_tol, iq_em_warm_jitter = iq_em_warm_jitter,
                iq_em_estep = iq_em_estep, iq_em_inner_iter = iq_em_inner_iter, ar1 = ar1,
                lambda_phi2_a = lambda_phi2_a, lambda_phi2_b = lambda_phi2_b,
                Q_identity = Q_identity, prior_phi = prior_phi, fit_method = fit_method,
                map_hessian = map_hessian, chains = chains, iter = iter, warmup = warmup,
                control = control, ar1_prev = ar1_prev)
  list(cv = cv, fit = fit,
       detection = bbqDetect(fit = fit, l = l, w = w, y = y, FAP0 = FAP0,
                             signal_position = signal_position, statistic = statistic),
       settings = list(prior = prior, pattern = pattern, l = l, w = w,
                       lambda_iq = best$lambda_iq, shrinkage = best[[hp]],
                       shrinkage_arg = hp, lambda_nc = lambda_nc, FAP0 = FAP0,
                       signal_position = signal_position, statistic = statistic,
                       arguments = attr(cv, "fixed_arguments")))
}
