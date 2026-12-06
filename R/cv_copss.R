#' Cross-Validation for Interquantile Shrinkage Model (getModel)
#'
#' COPSS-style order-preserved 2-fold CV for tuning hyperparameters
#' in the interquantile shrinkage quantile regression model. Two validation
#' losses are available: the exact unconstrained score-likelihood criterion
#' (default) and the average pinball (check) loss.
#'
#' @name cv_copss
NULL

#' Pinball (check) loss for quantile regression
#'
#' Computes the average pinball loss across observations and quantile levels.
#'
#' @param y_val Numeric vector of validation responses.
#' @param qhat Numeric matrix of predicted quantiles (n x m).
#' @param taus Numeric vector of quantile levels.
#' @return Scalar average pinball loss.
#' @keywords internal
pinball_loss <- function(y_val, qhat, taus) {
  n <- length(y_val)
  m <- length(taus)
  losses <- matrix(0, n, m)
  for (j in seq_len(m)) {
    u <- y_val - qhat[, j]
    losses[, j] <- u * (taus[j] - as.numeric(u < 0))
  }
  mean(losses)
}


#' Exact unconstrained score-likelihood loss for quantile regression
#'
#' Held-out version of the unrestricted score likelihood (manuscript Eq. (6)):
#' the quadratic form \eqn{vec(S)' (Q \otimes G)^{-1} vec(S) / (2 n)}, where S stacks the
#' EXACT (unsmoothed) quantile scores psi_qt = tau_q - 1\{y_t < qhat_qt\} along
#' the design directions, Q[a,b] = min(tau_a, tau_b) - tau_a tau_b is the
#' quantile kernel (the covariance of the exact score, which is why no smoothing
#' is applied here), and G = Z'Z/n is the Gram of the evaluation fold's design.
#' Equals the negative held-out score log-likelihood up to the model's own 1/(2n)
#' scaling, so lower is better. The non-crossing indicator and all penalties are
#' deliberately excluded: validation evaluates the data-fit term only.
#'
#' Mirrors the Stan likelihood block of \code{getModel} (same Cholesky solves,
#' same 1e-8 Gram ridge), with the smoothed sigmoid replaced by the exact
#' indicator because no gradients are needed at validation.
#'
#' @param y_val Numeric vector of validation responses.
#' @param qhat Numeric matrix of predicted quantiles (n x m).
#' @param taus Numeric vector of quantile levels.
#' @param Z_val Design matrix of the evaluation fold (n x (p + r)), the same
#'   \code{[1 | X | H]} layout used in the Stan score.
#' @param xi_lag,phi AR(1) error (\code{getModel(ar1 = TRUE)}): \code{xi_lag} is the
#'   n x m matrix of lags \eqn{\xi_{q,t-1} = y_{t-1} - \eta_{q,t-1}} (previous day of the
#'   full series, 0 for the first day) and \code{phi} the fitted \eqn{\phi_q}. The score
#'   is then evaluated at \eqn{\varepsilon_{q,t} = y_t - \eta_{q,t} - \phi_q \xi_{q,t-1}}
#'   and Eq. (6) gains its autoregressor term (Eqs. 7-11). \code{NULL}: i.i.d. errors.
#' @param Q_identity Use the identity matrix for \eqn{Q}, as in \code{getModel}.
#' @return Scalar loss (negative held-out score log-likelihood), or NA if the
#'   whitening factorization fails.
#' @keywords internal
score_loss <- function(y_val, qhat, taus, Z_val, xi_lag = NULL, phi = NULL,
                       Q_identity = FALSE) {
  n <- length(y_val)
  m <- length(taus)
  ar <- !is.null(xi_lag) && !is.null(phi)
  eps <- y_val - qhat
  if (ar) eps <- eps - sweep(xi_lag, 2, phi, "*")
  psi <- matrix(0, n, m)
  for (j in seq_len(m)) {
    psi[, j] <- taus[j] - as.numeric(eps[, j] < 0)
  }
  tryCatch({
    S <- crossprod(Z_val, psi)                       # (p+r) x m score matrix
    G <- crossprod(Z_val) / n
    diag(G) <- diag(G) + 1e-8                        # same tiny ridge as Stan
    Qk <- if (isTRUE(Q_identity)) diag(m) else outer(taus, taus, pmin) - tcrossprod(taus)
    L_G <- t(chol(G))
    A <- forwardsolve(L_G, S)                        # L_G^{-1} S
    B <- forwardsolve(t(chol(Qk)), t(A))             # L_Q^{-1} (L_G^{-1} S)'
    out <- 0.5 * sum(B * B) / n                      # tr(S' G^-1 S Q^-1) / (2n)
    if (ar) {                                        # autoregressor term, as in Stan
      Cf <- backsolve(t(L_G), forwardsolve(L_G, crossprod(Z_val, xi_lag) / n))
      Er <- xi_lag - Z_val %*% Cf                    # residualized lag (xi-tilde)
      d  <- colSums(Er * psi)
      K  <- Qk * crossprod(Er) / n + diag(1e-8, m)
      out <- out + 0.5 * sum(forwardsolve(t(chol(K)), d)^2) / n
    }
    out
  }, error = function(e) {
    warning("score_loss failed: ", e$message)
    NA_real_
  })
}


# Both losses are computed for every fit (the fits dominate the cost); `loss`
# only decides which one fills train_loss/val_loss and ranks the grid.
.bbq_cv_losses <- function(y_tr, eta_tr, y_val, eta_val, taus, Z_tr, Z_val,
                           xi_tr = NULL, xi_val = NULL, phi = NULL, Q_identity = FALSE) {
  # with the AR(1) error the tau_q-quantile is the conditional Q = eta + phi xi_{t-1}
  cq <- function(eta, xi) if (is.null(phi) || is.null(xi)) eta else eta + sweep(xi, 2, phi, "*")
  list(
    train_pinball = pinball_loss(y_tr, cq(eta_tr, xi_tr), taus),
    val_pinball   = pinball_loss(y_val, cq(eta_val, xi_val), taus),
    train_score   = score_loss(y_tr, eta_tr, taus, Z_tr, xi_tr, phi, Q_identity),
    val_score     = score_loss(y_val, eta_val, taus, Z_val, xi_val, phi, Q_identity)
  )
}

.bbq_cv_losses_na <- function() {
  list(train_pinball = NA_real_, val_pinball = NA_real_,
       train_score = NA_real_, val_score = NA_real_)
}


# Tuning grids and base_args are matched to getModel() formals BY NAME, and any
# name that is not a formal is silently dropped when the argument list is built.
# That silence is dangerous after a rename: a grid still carrying the old
# `lambda_iq` column would tune nothing while appearing to run normally. Fail
# loudly instead, and point at the rename when that is what happened.
.bbq_check_tuning_names <- function(grid_names, base_names, formal_names) {
  unknown <- setdiff(c(grid_names, base_names), formal_names)
  unknown <- unknown[nzchar(unknown)]
  if (!length(unknown)) return(invisible(TRUE))
  hint <- ""
  if ("lambda_iq" %in% unknown) {
    hint <- paste0(
      "\n  `lambda_iq` was renamed to `lambda_iq2` and is now the SQUARED weight: ",
      "the effective fusion rate is sqrt(lambda_iq2).\n  Replace lambda_iq = v with ",
      "lambda_iq2 = v^2 to reproduce previous results.")
  }
  stop("Unknown tuning argument(s) for getModel(): ",
       paste(sQuote(unknown), collapse = ", "), hint, call. = FALSE)
}



#' General grid search CV for getModel
#'
#' More flexible version that accepts a data.frame grid of hyperparameters.
#'
#' @param y Numeric vector of responses.
#' @param taus Numeric vector of quantile levels.
#' @param H,X Design matrices.
#' @param w Integer warm-up period.
#' @param grid data.frame with columns for hyperparameters (lambda_nc, etc.)
#' @param base_args Named list of additional arguments passed to getModel.
#' @param loss Validation loss used to rank the grid: \code{"score"} (default)
#'   is the exact unconstrained score-likelihood criterion of \code{score_loss};
#'   \code{"pinball"} restores the previous average pinball (check) loss. Both
#'   are always computed and returned; \code{loss} decides which one fills
#'   \code{train_loss}/\code{val_loss} and sorts the result.
#' @param seed Random seed.
#' @param verbose Print progress.
#' @param ar1_lag With \code{ar1 = TRUE} in \code{base_args}: how the lag
#'   \eqn{\xi_{q,t-1}} is formed in the odd/even folds. \code{"previous_fold_row"}
#'   (default): the previous row of the same fold (two days earlier), so each fold uses
#'   its own data only and no held-out response enters a training fit.
#'   \code{"previous_day"}: the previous day of the full series (a held-out day), in both
#'   the training fit (\code{getModel(ar1_prev = )}) and the validation score.
#'
#' @param cv_Q_identity Logical or \code{NULL} (default). The \eqn{Q} used to score the
#'   held-out NUSL (Eq. 18): \code{NULL} uses the fit's \code{Q_identity}; \code{FALSE}
#'   scores with the quantile kernel of Eq. (9) and \code{TRUE} with the identity, whatever
#'   \eqn{Q} the fold fits used. Only affects the validation score, not the fits.
#' @return data.frame with grid and CV losses (\code{train_loss}, \code{val_loss},
#'   \code{train_score}, \code{val_score}, \code{train_pinball}, \code{val_pinball}), plus \code{lambda_iq2_fit}, the mean over folds of the
#'   \eqn{\lambda_{iq}^2} each row's EM settled on (NA when the EM is off), which a
#'   caller can pass as the start of the final fit.
#'
#' @examples
#' \donttest{
#' set.seed(123)
#' n <- 200
#' y <- rnorm(n)
#' taus <- c(0.25, 0.5, 0.75)
#' H <- getSustainedShift(n, l = 20, w = 30)
#' grid <- data.frame(lambda_nc = c(2, 5, 10))
#' cv_result <- cv_copss_grid(y = y, taus = taus, H = H, w = 30, grid = grid)
#' }
#'
#' @export
cv_copss_grid <- function(y, taus, H, X = NULL, w, grid,
                              base_args = list(),
                              loss = c("score", "pinball"),
                              seed = 123,
                              verbose = TRUE,
                              ar1_lag = c("previous_fold_row", "previous_day"),
                              cv_Q_identity = NULL) {

  loss <- match.arg(loss)
  ar1_lag <- match.arg(ar1_lag)

  # Get getModel formals for default filling
  gm_formals <- as.list(formals(getModel))
  .bbq_check_tuning_names(names(grid), names(base_args), names(gm_formals))

  fit_and_score <- function(idx_train, idx_val, row_args, init_values = NULL) {
    # Convert factors to character
    row_args <- lapply(row_args, function(x) if (is.factor(x)) as.character(x) else x)
    base_args_l <- lapply(base_args, function(x) if (is.factor(x)) as.character(x) else x)

    H_tr <- H[idx_train, , drop = FALSE]
    H_val <- H[idx_val, , drop = FALSE]

    # Build full argument list
    full_args <- gm_formals
    full_args["y"] <- list(y[idx_train])
    full_args["taus"] <- list(taus)
    full_args["H"] <- list(H_tr)
    X_tr <- if (is.null(X)) NULL else as.matrix(X[idx_train, , drop = FALSE])
    full_args["X"] <- list(X_tr)
    # warm-up = the fold rows that fall in the ORIGINAL warm-up period (days 1..w), so the
    # reference prior of Sec. 2.3 is elicited from the same days as in the full-series fit
    full_args["w"] <- list(sum(idx_train <= w))
    full_args["fit_method"] <- list("map")
    full_args["seed"] <- list(seed)
    full_args["verbose"] <- list(FALSE)
    # The tuning fits use the SAME estimation procedure as the final fit: adaptive_iq
    # follows getModel()'s default (FALSE since 0.6.11), so lambda_iq2 is a grid column
    # and each tuning fit is one MAP fit at its row's values. Passing adaptive_iq = TRUE
    # in base_args runs the EM inside every fold instead.
    full_args["laplace_n_samples"] <- list(2000L)   # E-step draws for tuning; base_args may override
    # The tuning fits call getModel with getModel's own defaults for everything not in
    # base_args or the grid: the same chain, to the same stopping rule, as the final fit.

    # Override with base_args then row_args
    for (nm in names(base_args_l)) full_args[nm] <- list(base_args_l[[nm]])
    for (nm in names(row_args)) full_args[nm] <- list(row_args[[nm]])
    if (!is.null(init_values) && is.null(full_args[["map_init_values"]]))
      full_args["map_init_values"] <- list(init_values)
    # A full-series offset is cut to the fold like y, H and X.
    off_full <- full_args[["offset"]]
    if (!is.null(off_full) && length(off_full) == length(y))
      full_args["offset"] <- list(off_full[idx_train])
    # AR(1): the fold's rows are every other day, so the lag xi_{q,t-1} is built from
    # the PREVIOUS DAY of the full series (getModel(ar1_prev = )), not the previous row.
    is_ar <- isTRUE(full_args[["ar1"]])
    prev_rows <- function(idx) {
      pr <- idx - 1L; first <- pr < 1L; pr[first] <- 1L
      list(y = y[pr], H = H[pr, , drop = FALSE],
           X = if (is.null(X)) NULL else as.matrix(X[pr, , drop = FALSE]),
           offset = if (is.null(off_full) || length(off_full) != length(y)) NULL else off_full[pr],
           first = first)
    }
    if (is_ar && ar1_lag == "previous_day") full_args["ar1_prev"] <- list(prev_rows(idx_train))
    # The EM's E-step averages |d| over Laplace draws, so the Hessian is required
    # whenever the EM is on; without the EM the tuning fit needs no draws.
    full_args["map_hessian"] <- list(isTRUE(full_args[["adaptive_iq"]]))

    # Keep only valid arguments
    full_args <- full_args[intersect(names(full_args), names(gm_formals))]

    fit <- tryCatch({
      do.call(getModel, full_args)
    }, error = function(e) {
      # A wall-clock / CPU time-limit hit (from setTimeLimit in a caller) must
      # abort the whole CV rather than be silently downgraded to a skipped grid
      # point: the caller treats a timeout as an invalid run and redoes the
      # simulation from fresh data. Genuine numerical fit failures are still
      # tolerated (skip this grid point and continue).
      if (grepl("reached elapsed time limit|reached CPU time limit",
                conditionMessage(e))) stop(e)
      warning("Model fitting failed: ", e$message)
      return(NULL)
    })

    if (is.null(fit) || is.null(fit$map)) {
      return(.bbq_cv_losses_na())
    }

    par <- fit$map$par

    # Reconstruct design
    X_tr_design <- {
      X0 <- matrix(1, nrow = length(idx_train), ncol = 1)
      X_raw <- if (is.null(X)) NULL else as.matrix(X[idx_train, , drop = FALSE])
      out <- if (is.null(X_raw) || ncol(X_raw) == 0) X0 else cbind(X0, X_raw)
      storage.mode(out) <- "double"
      out
    }

    m <- length(taus)
    p <- ncol(X_tr_design)
    r <- ncol(H_tr)

    beta_vec <- par[grep("^beta\\[", names(par))]
    gamma_vec <- par[grep("^gamma\\[", names(par))]

    if (length(beta_vec) == 0) beta_vec <- rep(0, m * p)
    if (length(gamma_vec) == 0) gamma_vec <- rep(0, m * r)

    beta <- matrix(beta_vec, m, p, byrow = FALSE)
    gamma <- if (r > 0) matrix(gamma_vec, m, r, byrow = FALSE) else matrix(0, m, 0)

    # Training predictions: X*beta[q,] (incl. intercept) + H*gamma[q,]
    eta_tr <- matrix(0, nrow = length(idx_train), ncol = m)
    for (j in seq_len(m)) {
      eta_tr[, j] <- as.numeric(X_tr_design %*% beta[j, ]) +
        if (r > 0) as.numeric(H_tr %*% gamma[j, ]) else 0
    }

    # Validation predictions: X*beta[q,] (incl. intercept) + H*gamma[q,]
    X_val_raw <- if (is.null(X)) NULL else as.matrix(X[idx_val, , drop = FALSE])
    X_val <- {
      X0 <- matrix(1, nrow = length(idx_val), ncol = 1)
      out <- if (is.null(X_val_raw) || ncol(X_val_raw) == 0) X0 else cbind(X0, X_val_raw)
      storage.mode(out) <- "double"
      out
    }

    n_val <- length(idx_val)

    eta_val <- matrix(0, n_val, m)
    for (j in seq_len(m)) {
      eta_val[, j] <- as.numeric(X_val %*% beta[j, ]) +
        if (r > 0) as.numeric(H_val %*% gamma[j, ]) else 0
    }

    # responses on the modelling scale of the fit (log scale when log_flag = 1, with the
    # jitter replaced by its prior mean 0.5, as in getModel)
    y_mod <- function(v) if (isTRUE(as.integer(full_args[["log_flag"]]) == 1L))
      log(v + 0.5 * as.integer(full_args[["jittering"]])) else v
    xi_tr <- xi_val <- phi_hat <- NULL
    if (is_ar) {
      phi_hat <- as.numeric(par[sprintf("phi[%d]", seq_len(m))])
      lag_of <- function(idx) {                      # xi_{q,t-1} from the previous day
        pv <- prev_rows(idx)
        Zp <- cbind(1, if (is.null(pv$X)) NULL else pv$X)
        ep <- matrix(0, length(idx), m)
        for (j in seq_len(m))
          ep[, j] <- as.numeric(Zp %*% beta[j, ]) + if (r > 0) as.numeric(pv$H %*% gamma[j, ]) else 0
        if (!is.null(pv$offset)) ep <- ep + pv$offset
        (y_mod(pv$y) - ep) * (1 - as.numeric(pv$first))
      }
      if (ar1_lag == "previous_day") { xi_tr <- lag_of(idx_train); xi_val <- lag_of(idx_val) }
    }
    if (!is.null(off_full) && length(off_full) == length(y)) {
      eta_tr <- eta_tr + off_full[idx_train]; eta_val <- eta_val + off_full[idx_val]
    }
    if (is_ar && ar1_lag == "previous_fold_row") {   # lag = previous row of the same fold
      fold_lag <- function(yv, eta) rbind(0, (yv - eta)[-nrow(eta), , drop = FALSE])
      xi_tr  <- fold_lag(y_mod(y[idx_train]), eta_tr)
      xi_val <- fold_lag(y_mod(y[idx_val]), eta_val)
    }
    res <- .bbq_cv_losses(y_mod(y[idx_train]), eta_tr, y_mod(y[idx_val]), eta_val, taus,
                          Z_tr = cbind(X_tr_design, H_tr),
                          Z_val = cbind(X_val, H_val),
                          xi_tr = xi_tr, xi_val = xi_val, phi = phi_hat,
                          Q_identity = if (is.null(cv_Q_identity)) isTRUE(full_args[["Q_identity"]])
                                       else isTRUE(cv_Q_identity))
    res$lambda_iq2 <- if (!is.null(fit$iq_em) && isTRUE(fit$iq_em$adaptive))
      fit$iq_em$lambda_iq2 else NA_real_
    res$map_par <- par                      # fold MAP parameters, for cv_winner_init()
    res
  }

  idx_odd  <- seq(1, length(y), by = 2)
  idx_even <- seq(2, length(y), by = 2)

  tr_sel <- paste0("train_", loss)
  val_sel <- paste0("val_", loss)

  train_pinballs <- val_pinballs <- numeric(nrow(grid))
  train_scores <- val_scores <- numeric(nrow(grid))
  lambda_iq2_fit <- rep(NA_real_, nrow(grid))
  map_par <- vector("list", nrow(grid))

  report <- function(k, row_args, a, b) {
    if (!verbose) return(invisible(NULL))
    hp_str <- paste(
      sprintf("%s=%s", names(row_args), vapply(row_args, function(x) format(x, digits = 3), "")),
      collapse = ", "
    )
    message(sprintf("[cv_copss_grid] iter %d/%d | %s | %s: train=%.4f | val=%.4f",
                    k, nrow(grid), hp_str, loss,
                    (a[[tr_sel]] + b[[tr_sel]]) / 2, (a[[val_sel]] + b[[val_sel]]) / 2))
  }
  for (k in seq_len(nrow(grid))) {
    row_args <- as.list(grid[k, , drop = FALSE])
    # every grid row starts from the pilot and runs its own chain
    a <- fit_and_score(idx_odd, idx_even, row_args)
    b <- fit_and_score(idx_even, idx_odd, row_args)
    train_pinballs[k] <- (a$train_pinball + b$train_pinball) / 2
    val_pinballs[k]   <- (a$val_pinball + b$val_pinball) / 2
    train_scores[k]   <- (a$train_score + b$train_score) / 2
    val_scores[k]     <- (a$val_score + b$val_score) / 2
    lambda_iq2_fit[k] <- mean(c(a$lambda_iq2, b$lambda_iq2), na.rm = TRUE)
    map_par[[k]] <- list(a$map_par, b$map_par)
    report(k, row_args, a, b)
  }

  out <- cbind(grid,
               train_loss = if (loss == "score") train_scores else train_pinballs,
               val_loss   = if (loss == "score") val_scores else val_pinballs,
               train_pinball = train_pinballs, val_pinball = val_pinballs,
               train_score = train_scores, val_score = val_scores,
               lambda_iq2_fit = lambda_iq2_fit,
               cv_loss = loss)
  ord <- order(out$val_loss)
  out <- out[ord, ]
  rownames(out) <- NULL
  attr(out, "map_par") <- map_par[ord]   # fold MAP parameters per row, in the sorted order

  out
}

#' Starting values for the final fit from a cross-validation winner
#'
#' Averages the two fold MAP fits of grid row \code{k} of a \code{cv_copss_grid}
#' result (row 1 is the winner) and returns them as a list \code{beta0},
#' \code{betaX}, \code{gamma} for \code{getModel(map_init_values = )}. The folds
#' use the same design as the full series, so the averaged coefficients are on the
#' scale of the final fit and start the optimizer close to its solution.
#'
#' @param cv Result of \code{cv_copss_grid}.
#' @param k Grid row (in the sorted result); default 1, the winner.
#' @return A named list of starting values, or \code{NULL} when the fold fits were
#'   not recorded.
#' @noRd
cv_winner_init <- function(cv, k = 1L) {
  mp <- attr(cv, "map_par")
  if (is.null(mp) || length(mp) < k || is.null(mp[[k]])) return(NULL)
  pars <- Filter(Negate(is.null), mp[[k]])
  if (!length(pars)) return(NULL)
  nm <- Reduce(intersect, lapply(pars, names))
  avg <- Reduce(`+`, lapply(pars, function(p) p[nm])) / length(pars)
  .bbq_par_to_init(avg)
}

# Named MAP parameter vector ("beta0[1]", "gamma[2,3]", ...) -> list(beta0, betaX, gamma)
.bbq_par_to_init <- function(avg) {
  nm <- names(avg)
  pick <- function(prefix) {
    v <- avg[grep(paste0("^", prefix, "\\["), nm)]
    if (!length(v)) return(NULL)
    idx <- do.call(rbind, lapply(regmatches(names(v), regexpr("\\[.*\\]", names(v))),
                                 function(z) as.integer(strsplit(gsub("[][]", "", z), ",")[[1]])))
    if (ncol(idx) == 1L) return(as.array(as.numeric(v[order(idx[, 1])])))
    M <- matrix(0, max(idx[, 1]), max(idx[, 2]))
    M[idx] <- v
    M
  }
  out <- list(beta0 = pick("beta0"), betaX = pick("betaX"), gamma = pick("gamma"))
  Filter(Negate(is.null), out)
}

