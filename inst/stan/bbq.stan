
  data {
      int<lower=1> n;                  // observations
      int<lower=0> px;                 // user predictors in eta (X), excluding intercept
      int<lower=2> m;                  // quantiles
      int<lower=0> r;                  // predictors in eta (H)

      matrix[n, px] X;                 // n x px
      matrix[n, r] H;                  // n x r
      vector[n] y;
      vector[n] eta_offset;            // 'offset' is reserved in Stan >= 2.33
      vector[m] tau_q;
      vector[m] beta0_loc;
      vector<lower=0>[m] beta0_scale;

      real<lower=1e-12> base_scale;
      real<lower=0>      c_sigma;
      real<lower=0>      beta_sd;

      real<lower=0> lambda_nc;         // non-crossing penalty weight

      // Interquantile (fused lasso) shrinkage: SQUARED penalty weight.
      // Convention matches lambda_lasso2 / lambda_beta2: the stored quantity is
      // lambda^2 and the Laplace rate applied to |gamma[q]-gamma[q-1]| is its
      // square root. Held fixed within a fit; when adaptive_iq = 1 the value is
      // updated between fits by the EM recursion in getModel() (see .bbq_iq_em_step).
      real<lower=0> lambda_iq2;        // SQUARED L1 fusion weight on adjacent-quantile differences
      real<lower=0> iq_smooth2;        // squared smoothing constant of the absolute value in the IQ penalty

      real<lower=0> lambda_lasso2_a;
      real<lower=0> lambda_lasso2_b;
      int<lower=0, upper=1> adaptive_gamma;      // 1 = data-adaptive, 0 = fixed
      real<lower=0> lambda_lasso2_fixed;         // fixed value when adaptive_gamma = 0

      real<lower=0> lambda_beta2_a;
      real<lower=0> lambda_beta2_b;
      int<lower=0, upper=1> adaptive_beta;       // 1 = data-adaptive, 0 = fixed
      real<lower=0> lambda_beta2_fixed;          // fixed value when adaptive_beta = 0

      int<lower=0, upper=1> jittering;
      int<lower=0, upper=1> log_flag;

      // prior selectors
      int<lower=1, upper=6> prior_beta_code;
      int<lower=1, upper=6> prior_code;

      // beta spike-and-slab hyperparameters
      real<lower=0> beta_spike_sd;
      real<lower=0> beta_slab_sd;
      real<lower=0> beta_slab_pi_a;
      real<lower=0> beta_slab_pi_b;

      // spike-and-slab hyperparameters
      real<lower=0> spike_sd;
      real<lower=0> slab_sd;
      real<lower=0> slab_pi_a;
      real<lower=0> slab_pi_b;

      // Data-driven IQ shrinkage weights (from pilot quantile regressions)
      int<lower=0> p_slope;
      matrix[m-1, r] w_iq_gamma;
      matrix[m-1, p_slope] w_iq_beta;

      // AR(1) error, Eq. (1): xi_{q,t} = phi_q xi_{q,t-1} + epsilon_{q,t},
      // phi_q = 2 / (1 + exp(-varphi_q)) - 1 (Jones 1980)
      int<lower=0, upper=1> ar1;
      int<lower=0, upper=1> phi_adaptive;   // 1 = adaptive LASSO on varphi_q; 0 = uniform (no prior term)
      real<lower=0> lambda_phi2_a;
      real<lower=0> lambda_phi2_b;

      // 1 = Q is the m x m identity matrix; 0 = quantile kernel of Eq. (9)
      int<lower=0, upper=1> Q_identity;

      // AR(1) lag taken from outside the fitted rows (cross-validation folds, whose rows
      // are not consecutive days): for row i, the previous day's response, design and
      // offset in the full series; is_first[i] = 1 when that day does not exist
      // (xi_{q,0} = 0). has_prev = 0: the previous row of the fitted series is used.
      int<lower=0, upper=1> has_prev;
      vector[n * has_prev] y_prev;
      matrix[n * has_prev, px] X_prev;
      matrix[n * has_prev, r] H_prev;
      vector[n * has_prev] off_prev;
      array[n * has_prev] int<lower=0, upper=1> is_first;
  }

  transformed data {
      // previous-day response on the modelling scale (log scale when log_flag = 1;
      // the jitter is replaced by its prior mean 0.5, as on the R side)
      vector[n * has_prev] y_prev_eff = y_prev;
      if (has_prev == 1 && log_flag == 1) y_prev_eff = log(y_prev + 0.5 * jittering);

      // Quantile kernel Q[a,b] = min(tau_a, tau_b) - tau_a * tau_b, or the identity
      matrix[m, m] Q;
      for (a in 1:m)
        for (b in 1:m)
          Q[a, b] = (Q_identity == 1) ? (a == b ? 1.0 : 0.0)
                                      : fmin(tau_q[a], tau_q[b]) - tau_q[a] * tau_q[b];

      // Combined X design with explicit intercept
      int p = px + 1;
      matrix[n, p] X_design;
      for (i in 1:n) {
        X_design[i, 1] = 1;
        if (px > 0) {
          for (j in 1:px)
            X_design[i, j + 1] = X[i, j];
        }
      }

      // Combined design Z = [X | H] (n x pr)
      int pr = p + r;
      matrix[n, pr] Z;
      {
        for (j in 1:p)
          for (i in 1:n)
            Z[i, j] = X_design[i, j];

        if (r > 0) {
          for (j in 1:r)
            for (i in 1:n)
              Z[i, p + j] = H[i, j];
        }
      }

      // Gram for score: Gs = Z'Z / n and its Cholesky
      matrix[pr, pr] Gs;
      matrix[pr, pr] L_Gs;
      if (pr > 0) {
        matrix[pr, n] Zt = Z';
        Gs = (Zt * Z) / n;
        for (k in 1:pr) Gs[k, k] = Gs[k, k] + 1e-8;  // tiny ridge
        L_Gs = cholesky_decompose(Gs);
      } else {
        Gs   = rep_matrix(0, 0, 0);
        L_Gs = rep_matrix(0, 0, 0);
      }

      // IQ shrinkage weights are now data-driven (passed as w_iq_gamma, w_iq_beta)
      // Computed from pilot quantile regression estimates in R
  }

  parameters {
      // Per-quantile intercept and user X-coefficients
      vector[m] beta0;
      matrix[m, px] betaX;

      // H-coefficients
      matrix[m, r] gamma;

      // Hierarchy latents exist only for the prior that uses them (size 0 otherwise),
      // so the Hessian is over the active parameters only.
      // 0.6.8: the normal-scale latents (sigma2_*) of the LASSO-type hierarchies are
      // INTEGRATED OUT (their joint mode does not exist: the density is unbounded as a
      // scale -> 0 with its coefficients); the MAP is taken on the marginal prior. Only
      // the local rates of the adaptive LASSO and the block mixers of the heterogeneous
      // group LASSO remain as parameters.
      // Local adaptive shrinkage rates for beta adaptive lasso
      matrix<lower=0>[m, px * (prior_beta_code == 6)] lambda2_beta_local;

      // Local adaptive shrinkage rates for adaptive lasso
      matrix<lower=0>[m, r * (prior_code == 5)] lambda2_gamma_local;

      // 0.6.9: the global rates and the mixing weights exist only for the priors that use
      // them (length 1) and are absent otherwise (length 0), so no unidentified parameter
      // is left in the Hessian. Stan names them lambda_lasso2[1], pi_slab[1], ...
      // Global beta shrinkage rate (learned when adaptive_beta = 1; betaX LASSO-type priors)
      vector<lower=0>[(px > 0 && adaptive_beta == 1 && (prior_beta_code == 2 || prior_beta_code == 4 || prior_beta_code == 5)) ? 1 : 0] lambda_beta2;

      // Global LASSO rate (learned when adaptive_gamma = 1; gamma LASSO-type priors)
      vector<lower=0>[(r > 0 && adaptive_gamma == 1 && (prior_code == 1 || prior_code == 2 || prior_code == 4)) ? 1 : 0] lambda_lasso2;

      // Spike-and-slab mixing weights
      vector<lower=0, upper=1>[(px > 0 && prior_beta_code == 3) ? 1 : 0] pi_slab_beta;
      vector<lower=0, upper=1>[(prior_code == 3 || prior_code == 6) ? 1 : 0] pi_slab;

      // Group-level mixer for beta hetero group lasso
      vector<lower=0>[px * (prior_beta_code == 5)] omega_beta_group;

      // Group-level mixer for hetero group lasso (Levy)
      // One per time block (consistent with group lasso grouping)
      vector<lower=0>[r * (prior_code == 4)] omega_group;

      // jitter variable (only when jittering = 1)
      vector<lower=1e-12, upper = 1>[n * jittering] u;

      // AR(1) error: unconstrained parameters varphi_q (one per quantile level) and,
      // for the adaptive LASSO, one rate lambda_{phi,q}^2 per quantile level
      vector[m * ar1] varphi;
      vector<lower=0>[m * ar1 * phi_adaptive] lambda_phi2;
  }

  transformed parameters {
      matrix[m, px + 1] beta;
      for (q in 1:m) {
        beta[q, 1] = beta0[q];
        if (px > 0) {
          for (j in 1:px)
            beta[q, j + 1] = betaX[q, j];
        }
      }

      // Smoothing bandwidth (FGH rule-of-thumb; computed on the R side as base_scale)
      real<lower=1e-12> smooth_T = base_scale;

      vector[n] y_eff;
      y_eff = y;

      if (jittering == 1) {
        y_eff = y_eff + u;
      }
      if (log_flag == 1) {
        y_eff = log(y_eff);
      }

      vector[m-1] dtau;
      for (q in 1:(m-1)) dtau[q] = tau_q[q+1] - tau_q[q];

      // AR(1) coefficients phi_q in (-1, 1) (Jones 1980); 0 without the AR(1) error
      vector[m] phi = rep_vector(0, m);
      if (ar1 == 1)
        for (q in 1:m) phi[q] = 2 / (1 + exp(-varphi[q])) - 1;
  }

  model {

      // jitter prior
      u ~ beta(1, 1);

      // AR(1) prior. Adaptive LASSO in the Park & Casella (2008) form:
      // varphi_q | omega_q^2 ~ N(0, omega_q^2), omega_q^2 | lambda_{phi,q} ~ Exp(lambda_{phi,q}^2 / 2),
      // lambda_{phi,q}^2 ~ Gamma(a, b); omega_q^2 integrated out -> Laplace with rate lambda_{phi,q}.
      // Uniform: phi_q ~ Uniform(-1, 1) on phi_q itself (Chen et al. 2026). Its density is
      // constant on (-1, 1), so it adds nothing to the target, and the MAP of phi_q is the
      // maximizer over (-1, 1); varphi_q is only the device that keeps phi_q inside (-1, 1).
      if (ar1 == 1 && phi_adaptive == 1) {
        for (q in 1:m) {
          lambda_phi2[q] ~ gamma(lambda_phi2_a, lambda_phi2_b);
          target += double_exponential_lpdf(varphi[q] | 0, inv_sqrt(lambda_phi2[q]));
        }
      }

      // beta0 prior (per-quantile intercept; informative warm-up-window prior)
      beta0 ~ normal(beta0_loc, beta0_scale);

      // betaX prior (user covariates only)
      if (px > 0) {
        if (prior_beta_code == 1) {
          to_vector(betaX) ~ normal(0, beta_sd);
        } else if (prior_beta_code == 2) {
          real lambda_beta2_eff;
          if (adaptive_beta == 1) {
            lambda_beta2[1] ~ gamma(lambda_beta2_a, lambda_beta2_b);
            lambda_beta2_eff = lambda_beta2[1];
          } else {
            lambda_beta2_eff = lambda_beta2_fixed;
          }
          // marginal of the Park & Casella hierarchy: Laplace with rate sqrt(lambda_beta2)
          for (j in 1:m) {
            for (i in 1:px) {
              target += double_exponential_lpdf(betaX[j, i] | 0, inv_sqrt(lambda_beta2_eff));
            }
          }
        } else if (prior_beta_code == 6) {
          // adaptive lasso on the slopes: local rates with the gamma hyperprior
          // directly (Leng, Tran & Nott 2014, Eq. 7); no global rate in this branch;
          // the normal scale is integrated out -> Laplace with rate sqrt(lambda2_local)
          for (j in 1:m) {
            for (i in 1:px) {
              lambda2_beta_local[j, i] ~ gamma(lambda_beta2_a, lambda_beta2_b);
              target += double_exponential_lpdf(betaX[j, i] | 0, inv_sqrt(lambda2_beta_local[j, i]));
            }
          }
        } else if (prior_beta_code == 3) {
          pi_slab_beta[1] ~ beta(beta_slab_pi_a, beta_slab_pi_b);
          for (j in 1:m) {
            for (i in 1:px) {
              target += log_mix(
                pi_slab_beta[1],
                normal_lpdf(betaX[j, i] | 0, beta_slab_sd),
                normal_lpdf(betaX[j, i] | 0, beta_spike_sd)
              );
            }
          }
        } else if (prior_beta_code == 4) {
          real lambda_beta2_eff;
          if (adaptive_beta == 1) {
            lambda_beta2[1] ~ gamma(lambda_beta2_a, lambda_beta2_b);
            lambda_beta2_eff = lambda_beta2[1];
          } else {
            lambda_beta2_eff = lambda_beta2_fixed;
          }
          // marginal of the Kyung et al. (2010) group hierarchy: lambda^m exp(-lambda ||betaX_i||)
          {
            real lam_b = sqrt(lambda_beta2_eff);
            real c_grp_b = -0.5 * (m + 1) * log2() - 0.5 * (m - 1) * log(2 * pi()) - lgamma(0.5 * (m + 1));
            for (i in 1:px)
              target += m * log(lam_b) - lam_b * sqrt(dot_self(col(betaX, i)) + iq_smooth2) + c_grp_b;
          }
        } else if (prior_beta_code == 5) {
          real c_levy_beta;
          real lambda_beta2_eff;
          if (adaptive_beta == 1) {
            lambda_beta2[1] ~ gamma(lambda_beta2_a, lambda_beta2_b);
            lambda_beta2_eff = lambda_beta2[1];
          } else {
            lambda_beta2_eff = lambda_beta2_fixed;
          }
          c_levy_beta = lambda_beta2_eff;
          for (i in 1:px) {
            omega_beta_group[i] ~ inv_gamma(0.5, 0.5 * c_levy_beta);
            // normal scale integrated out -> Laplace with rate sqrt(omega_i)
            for (j in 1:m) {
              target += double_exponential_lpdf(betaX[j, i] | 0, inv_sqrt(omega_beta_group[i]));
            }
          }
        }
      }

      // ----- Score-based likelihood using Z = [X | H] with logit smoothing -----
      {
        if ((p + r) > 0) {
          matrix[pr, m] S;
          // AR(1): lagged errors xi_{q,t-1} (the autoregressor row of v_t) and psi_{q,t}
          matrix[n * ar1, m] XL;
          matrix[n * ar1, m] PSI;

          for (q in 1:m) {
            vector[pr] s_q = rep_vector(0.0, pr);
            real xi_prev = 0;                  // xi_{q,0} = 0
            for (i in 1:n) {
              real xb = dot_product(to_vector(row(X_design, i)), to_vector(beta[q]));
              real hb = (r > 0) ? dot_product(to_vector(row(H, i)), to_vector(gamma[q])) : 0;

              real eta = xb + hb + eta_offset[i];
              // Eq. (1): xi_{q,t} = y_t - eta_{q,t}; Eq. (13) scores epsilon_{q,t} = xi_{q,t} - phi_q xi_{q,t-1}
              real xi = y_eff[i] - eta;
              if (has_prev == 1) {             // previous day from the full series
                if (is_first[i] == 1) {
                  xi_prev = 0;
                } else {
                  real xb_p = beta[q, 1] + ((px > 0) ? dot_product(to_vector(row(X_prev, i)), to_vector(betaX[q])) : 0);
                  real hb_p = (r > 0) ? dot_product(to_vector(row(H_prev, i)), to_vector(gamma[q])) : 0;
                  xi_prev = y_prev_eff[i] - (xb_p + hb_p + off_prev[i]);
                }
              }
              real r_i = xi - phi[q] * xi_prev;

              real z  = fmin(20, fmax(-20, -r_i / smooth_T));
              real Ilt = inv_logit(z);
              real psi = tau_q[q] - Ilt;
              if (ar1 == 1) { XL[i, q] = xi_prev; PSI[i, q] = psi; }
              xi_prev = xi;

              s_q[1:p]      += to_vector(row(X_design, i)) * psi;
              if (r > 0) s_q[(p+1):pr] += to_vector(row(H, i)) * psi;
            }
            S[, q] = s_q;
          }

          matrix[m, m] L_Q = cholesky_decompose(Q);
          matrix[pr, m] A = mdivide_left_tri_low(L_Gs, S);
          matrix[m, pr] B = mdivide_left_tri_low(L_Q, A');

          target += -0.5 * dot_self(to_vector(B)) / n;

          // AR(1): v_{q,t} = (1, x_t', h_t', xi_{q,t-1})'. The (a,b) block of W^{-1} is
          // Q_ab (1/T) sum_t v_{a,t} v_{b,t}'. By the partitioned inverse, the score likelihood
          // splits exactly into the term above plus d' (Q o R)^{-1} d / (2T), where
          // e_q = xi_{q,t-1} - Z G^{-1} g_q (g_q = Z' xi_{q,t-1} / T), d_q = sum_t e_{q,t} psi_{q,t},
          // and R_ab = (1/T) sum_t e_{a,t} e_{b,t}.
          if (ar1 == 1) {
            matrix[pr, m] Gq = (Z' * XL) / n;
            matrix[pr, m] Cf = mdivide_right_tri_low(mdivide_left_tri_low(L_Gs, Gq)', L_Gs)';
            matrix[n, m] Er = XL - Z * Cf;
            vector[m] d = columns_dot_product(Er, PSI)';
            matrix[m, m] Kphi = Q .* (crossprod(Er) / n);
            for (k in 1:m) Kphi[k, k] = Kphi[k, k] + 1e-8;
            target += -0.5 * dot_self(mdivide_left_tri_low(cholesky_decompose(Kphi), d)) / n;
          }
        }
      }

      // ----- Priors on gamma (H-coefficients) -----
      if (r > 0) {

        // Determine effective lambda_lasso2 value for lasso-type priors.
        // Global rate lambda^2 with its gamma hyperprior (Park & Casella 2008, Sec. 3.2):
        // used by the LASSO, group LASSO and heterogeneous group LASSO. The adaptive
        // LASSO (code 5) has no global rate: each local rate carries the gamma
        // hyperprior directly (Leng, Tran & Nott 2014, Eq. 7) -- Appendix B.
        real lambda_lasso2_eff;
        if (prior_code != 3 && prior_code != 5 && prior_code != 6) {
          if (adaptive_gamma == 1) {
            lambda_lasso2[1] ~ gamma(lambda_lasso2_a, lambda_lasso2_b);
            lambda_lasso2_eff = lambda_lasso2[1];
          } else {
            lambda_lasso2_eff = lambda_lasso2_fixed;
          }
        } else {
          lambda_lasso2_eff = lambda_lasso2_fixed;
        }

        // 1 = group lasso: marginal of the Kyung et al. (2010) hierarchy (6),
        //     sigma2_j ~ Gamma((m+1)/2, lambda^2/2), gamma_j | sigma2_j ~ N_m(0, sigma2_j I):
        //     p(gamma_j) = lambda^m 2^{-(m+1)/2} (2 pi)^{-(m-1)/2} / Gamma((m+1)/2) exp(-lambda ||gamma_j||_2).
        //     The norm is smoothed with the IQ constant (exact when iq_smooth2 = 0).
        if (prior_code == 1) {
          real lam = sqrt(lambda_lasso2_eff);
          real c_grp = -0.5 * (m + 1) * log2() - 0.5 * (m - 1) * log(2 * pi()) - lgamma(0.5 * (m + 1));
          for (i in 1:r) {
            target += m * log(lam) - lam * sqrt(dot_self(col(gamma, i)) + iq_smooth2) + c_grp;
          }

        // 2 = lasso: marginal of the Park & Casella (2008) hierarchy, Laplace with rate lambda
        } else if (prior_code == 2) {
          for (j in 1:m) {
            for (i in 1:r) {
              target += double_exponential_lpdf(gamma[j, i] | 0, inv_sqrt(lambda_lasso2_eff));
            }
          }

        // 5 = adaptive lasso with coefficient-specific local rates, each with the
        //     conjugate gamma hyperprior Gamma(a, b) of Leng, Tran & Nott (2014), Eq. (7)
        //     (their r = a, delta = b); no global rate in this branch (Appendix B).
        //     The normal scale is integrated out: gamma_qj | lambda2_qj ~ Laplace(rate sqrt(lambda2_qj)).
        } else if (prior_code == 5) {
          for (j in 1:m) {
            for (i in 1:r) {
              lambda2_gamma_local[j, i] ~ gamma(lambda_lasso2_a, lambda_lasso2_b);
              target += double_exponential_lpdf(gamma[j, i] | 0, inv_sqrt(lambda2_gamma_local[j, i]));
            }
          }

        // 3 = spike-and-slab
        } else if (prior_code == 3) {
          pi_slab[1] ~ beta(slab_pi_a, slab_pi_b);
          for (j in 1:m) {
            for (i in 1:r) {
              target += log_mix(
                pi_slab[1],
                normal_lpdf(gamma[j, i] | 0, slab_sd),
                normal_lpdf(gamma[j, i] | 0, spike_sd)
              );
            }
          }

        // 4 = heterogeneous group lasso with Levy mixing
        // Groups by time block (consistent with group lasso prior_code=1)
        // omega_group[i]: block-level Levy scale (one per time block), kept as a parameter
        // element scales integrated out: gamma_qj | omega_i ~ Laplace(rate sqrt(omega_i))
        } else if (prior_code == 4) {
          real c_levy = lambda_lasso2_eff;
          for (i in 1:r) {
            omega_group[i] ~ inv_gamma(0.5, 0.5 * c_levy);
            for (j in 1:m) {
              target += double_exponential_lpdf(gamma[j, i] | 0, inv_sqrt(omega_group[i]));
            }
          }

        // 6 = spike-and-slab LASSO (Laplace spike + Laplace slab; Rockova & George 2018).
        // The Laplace spike contributes zero curvature away from 0, so the Laplace-
        // approximation posterior variance is driven by the likelihood (honest) rather
        // than a tiny prior variance -- avoids the near-Dirac Gaussian-spike degeneracy.
        } else if (prior_code == 6) {
          pi_slab[1] ~ beta(slab_pi_a, slab_pi_b);
          for (j in 1:m) {
            for (i in 1:r) {
              // Appendix B writes the components as Laplace(0, sigma^2) with sigma^2 a
              // VARIANCE; Stan's double_exponential takes the scale b, Var = 2 b^2,
              // so b = sigma / sqrt(2) (author's alignment ruling, 2026-09-04).
              target += log_mix(
                pi_slab[1],
                double_exponential_lpdf(gamma[j, i] | 0, slab_sd / sqrt2()),
                double_exponential_lpdf(gamma[j, i] | 0, spike_sd / sqrt2())
              );
            }
          }
        }
      }

      // ---- Non-crossing penalty, Eq. (14), on the conditional quantile ----
      // Q_{tau_q}(t) = eta_{q,t} + phi_q xi_{q,t-1}, xi_{q,0} = 0 (= eta_{q,t} without AR(1))
      {
        real pen = 0;
        vector[m] xi_lag = rep_vector(0, m);

        for (i in 1:n) {
          vector[m] eta_row;
          vector[m] Q_row;
          for (q in 1:m) {
            real xb = dot_product(to_vector(row(X_design, i)), to_vector(beta[q]));
            real hb = (r > 0) ? dot_product(to_vector(row(H, i)), to_vector(gamma[q])) : 0;
            eta_row[q] = xb + hb + eta_offset[i];
            if (has_prev == 1) {                 // previous day from the full series
              if (is_first[i] == 1) {
                xi_lag[q] = 0;
              } else {
                real xb_p = beta[q, 1] + ((px > 0) ? dot_product(to_vector(row(X_prev, i)), to_vector(betaX[q])) : 0);
                real hb_p = (r > 0) ? dot_product(to_vector(row(H_prev, i)), to_vector(gamma[q])) : 0;
                xi_lag[q] = y_prev_eff[i] - (xb_p + hb_p + off_prev[i]);
              }
            }
            Q_row[q] = eta_row[q] + phi[q] * xi_lag[q];
          }
          xi_lag = y_eff[i] - eta_row;

          // Non-crossing penalty: penalize negative derivatives
          for (q in 1:(m-1)) {
            real dfdtau = (Q_row[q + 1] - Q_row[q]) / dtau[q];
            pen += fmax(0, -dfdtau);
          }
        }

        pen /= (n * (m - 1));
        target += - lambda_nc * pen;
      }

      // ---- Interquantile (fused lasso) shrinkage penalty ----
      // Penalizes |coef[q] - coef[q-1]| with IQ weights (more shrinkage at outer quantiles)
      // Applied to gamma and betaX slopes (NOT the intercept beta0)
      {
        // Effective IQ penalty weight is the SQUARE ROOT of lambda_iq2, mirroring
        // the lambda_lasso2 convention where the stored quantity is lambda^2 and
        // the Laplace rate is lambda. Fixed within a fit; updated across fits by EM.
        real lambda_iq_eff = sqrt(lambda_iq2);

        if (lambda_iq_eff > 0) {
          real pen_iq_gamma = 0;
          real pen_iq_beta = 0;
          int n_components = 0;

          // Penalty on gamma (H-coefficients / change-point effects)
          if (r > 0) {
            for (j in 1:r) {
              for (q in 2:m) {
                pen_iq_gamma += w_iq_gamma[q-1, j] * sqrt(square(gamma[q, j] - gamma[q-1, j]) + iq_smooth2);
              }
            }
            pen_iq_gamma /= (r * (m - 1));
            n_components += 1;
          }

          // Penalty on beta (X-coefficients EXCLUDING intercept)
          // Note: Column 1 of X is the intercept - do NOT penalize it
          // (Jiang, Wang, & Bondell 2013 only penalize slope coefficients)
          if (p_slope > 0) {
            for (j in 1:p_slope) {
              for (q in 2:m) {
                pen_iq_beta += w_iq_beta[q-1, j] * sqrt(square(beta[q, j+1] - beta[q-1, j+1]) + iq_smooth2);
              }
            }
            pen_iq_beta /= (p_slope * (m - 1));
            n_components += 1;
          }

          // Average across components
          if (n_components > 0) {
            real pen_iq_total = (pen_iq_gamma + pen_iq_beta) / n_components;
            target += - lambda_iq_eff * pen_iq_total;
          }
        }
      }

      // Jacobian adjustment for log transform
      if (log_flag == 1) {
        if (jittering == 1) {
          target += -sum(log(y + u));
        } else {
          target += -sum(log(y));
        }
      }
  }
  
