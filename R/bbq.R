# BBQ: Bayesian bi-aspect quantile change-point detection (manuscript workflow)
#
# Thin wrappers that run the procedure of the BBQ manuscript (three quantiles,
# Q and QSS bases, unadjusted UI decisions) by calling the existing functions
# with the manuscript's settings. No estimation or inference code lives here:
#   design          -> getSustainedShift / getIsolatedShift          (Sec. 2.1)
#   tuning          -> cv_copss_grid, score loss                     (Sec. 2.5, Eq. 18)
#   final fit       -> getModel, MAP + Hessian Laplace draws         (Secs. 2.2-2.4)
#   detection       -> detectChangepoints_gamma, UI, raw, score      (Sec. 3, Eqs. 20-25)

.bbq_tau_levels <- c(0.25, 0.50, 0.75)

# The prior-specific shrinkage hyperparameter tuned by cross-validation (Sec. 2.5):
# the spike standard deviation for the spike-and-slab-type priors, the gamma
# hyperprior rate b_lambda (a_lambda = 1, Appendix B) for the LASSO-type priors.
.bbq_shrinkage_arg <- function(prior) {
  if (prior %in% c("spike_slab", "spike_slab_lasso")) "spike_sd" else "lambda_lasso2_b"
}

.bbq_shrinkage_grid <- function(prior) {
  if (prior %in% c("spike_slab", "spike_slab_lasso")) c(0.10, 0.15, 0.25, 0.40)
  else c(0.01, 0.05, 0.10, 0.50, 1.00)
}

#' Design shift matrix for BBQ
#'
#' The block design of manuscript Section 2.1: \eqn{r = \lceil (T - w)/l \rceil}
#' columns after a warm-up of \code{w} observations. Calls
#' \code{\link{getSustainedShift}} or \code{\link{getIsolatedShift}}.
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
#' Order-preserved two-fold (odd/even) cross-validation of manuscript Section 2.5,
#' ranked by the negative unrestricted score likelihood of Eq. (18). The grid
#' crosses the interquantile weight \eqn{\lambda_{iq}} with the prior-specific
#' shrinkage hyperparameter (Section 4): the spike standard deviation for
#' \code{"spike_slab"} and \code{"spike_slab_lasso"}, the hyperprior rate
#' \eqn{b_\lambda} (with \eqn{a_\lambda = 1}) for the LASSO-type priors. The
#' non-crossing weight is fixed. Calls \code{\link{cv_copss_grid}} with
#' \code{loss = "score"} at \eqn{\tau = (0.25, 0.50, 0.75)}.
#'
#' @param y Numeric series.
#' @param l Block length.
#' @param w Warm-up period.
#' @param prior Prior on the shift coefficients (Section 2.3, Appendix B).
#' @param pattern \code{"sustained"} or \code{"isolated"} (see \code{\link{bbqDesign}}).
#' @param lambda_iq Grid of interquantile weights \eqn{\lambda_{iq}} of Eq. (15).
#'   Passed to \code{getModel} as \code{lambda_iq2 = lambda_iq^2}, since
#'   \code{getModel} applies the square root of \code{lambda_iq2}.
#' @param shrinkage Grid of the prior-specific shrinkage hyperparameter; the
#'   Section 4 grid for \code{prior} when \code{NULL}.
#' @param lambda_nc Non-crossing weight \eqn{\lambda_{nc}} of Eq. (14).
#' @param seed Random seed.
#' @param verbose Print progress.
#' @param ar1 \code{FALSE} (default): i.i.d. errors. \code{TRUE}: the AR(1) error of Eq. (1),
#'   one coefficient \eqn{\phi_q} per quantile level (see \code{\link{getModel}}).
#' @param prior_phi Prior on \eqn{\varphi_q} when \code{ar1 = TRUE}: \code{"adaptive_lasso"}
#'   (default; Leng, Tran and Nott 2014, one rate per quantile level) or \code{"uniform"}
#'   (\eqn{\phi_q \sim} Uniform(-1, 1), as in Chen et al. 2026).
#' @param Q_identity \code{FALSE} (default): the quantile kernel \eqn{Q} of Eq. (9).
#'   \code{TRUE}: \eqn{Q} is the identity matrix.
#' @param spike_sd,slab_sd Standard deviations \eqn{\sigma_{spike}} and \eqn{\sigma_{slab}}
#'   of the spike and slab components (spike-and-slab and spike-and-slab LASSO priors,
#'   Eq. 16). Defaults 0.1 and 2.
#' @param slab_pi_a,slab_pi_b Shape parameters \eqn{a_\pi, b_\pi} of the Beta prior on
#'   the mixing weight \eqn{\pi_{slab}}. Defaults 1 and 1.
#' @param lambda_lasso2_a,lambda_lasso2_b Shape \eqn{a_\lambda} and rate \eqn{b_\lambda}
#'   of the Gamma hyperprior on \eqn{\lambda^2} for the LASSO-type priors (Appendix B).
#'   Defaults 1 and 0.05.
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
#' MAP estimation of the penalized log-posterior of manuscript Eq. (17) at
#' \eqn{\tau = (0.25, 0.50, 0.75)}, initialized at the \code{rq.fit.lasso} pilot,
#' with posterior draws from the Hessian-based Laplace approximation. Calls
#' \code{\link{getModel}} with \code{fit_method = "map"} and
#' \code{map_hessian = TRUE}; \code{getModel} stops when the Hessian-based
#' Laplace approximation is unavailable. With the same \code{seed}, repeated
#' calls return identical fits and draws.
#'
#' @inheritParams bbqTune
#' @param verbose Passed to \code{\link{getModel}}.
#' @param ar1_lag Passed to \code{\link{cv_copss_grid}}: how the AR(1) lag is formed in
#'   the cross-validation folds (\code{"previous_fold_row"}, the default, or
#'   \code{"previous_day"}).
#' @param ar1_prev Passed to \code{\link{getModel}} (default \code{NULL}: the fitted
#'   series is consecutive days).
#' @param fit_method,map_hessian,chains,iter,warmup,control Passed to
#'   \code{\link{getModel}}. The defaults (\code{fit_method = "map"},
#'   \code{map_hessian = TRUE}) give the MAP estimate with Hessian-based Laplace draws
#'   of the manuscript; \code{chains}, \code{iter}, \code{warmup}, \code{control} apply
#'   only to \code{fit_method = "mcmc"} or \code{"map_mcmc"}.
#' @param lambda_iq Interquantile weight \eqn{\lambda_{iq}} (scalar).
#' @param shrinkage Optional (default \code{NULL}). The prior-specific hyperparameter
#'   tuned by \code{\link{bbqTune}}, given as one scalar: it sets \code{spike_sd} for
#'   the spike-type priors and \code{lambda_lasso2_b} for the LASSO-type priors. It is
#'   an error to give it together with a different value of that argument.
#' @param n_draws Number of Laplace posterior draws \eqn{S}. The default 20000 is the
#'   number used in the simulation study: the decorrelation of Eq. (20) uses a
#'   covariance estimated from these draws, and fewer draws inflate the false alarm
#'   probability above its nominal level.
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
#' Section 3 of the manuscript: posterior decorrelation (Eq. 20), the block UI
#' statistic with its posterior probability and charting constant (Eq. 21) on
#' the quantile basis and on the QSS basis (median and IQR shifts, Eqs. 23-24),
#' unadjusted block decisions at \eqn{FAP_0}, cell signals within OOC blocks at
#' the block constant, and localization within each OOC block by the score
#' criterion of Eq. (25) by default. Calls \code{\link{detectChangepoints_gamma}} with
#' \code{basis = c("quantile", "qss")}, \code{statistic = "ui"} and
#' \code{adjust = "raw"}.
#'
#' @param fit A fit from \code{\link{bbqFit}}.
#' @param l Block length.
#' @param w Warm-up period.
#' @param y The series (defaults to \code{fit$y}).
#' @param FAP0 Nominal false alarm probability.
#' @param signal_position How the change-point is placed within each OOC block:
#'   \code{"score"} (default, Eq. 25), \code{"first"}, \code{"last"},
#'   \code{"middle"}, \code{"max_deviation"} or \code{"pinball"}; see
#'   \code{\link{detectChangepoints_gamma}}. It does not change which blocks or
#'   cells are flagged.
#' @param statistic \code{"ui"} (default): the block UI rule of Section 3.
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
#' Runs the manuscript workflow end to end: \code{\link{bbqTune}} over the
#' Section 4 grid, \code{\link{bbqFit}} on the full series at the selected
#' configuration, and \code{\link{bbqDetect}}.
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
