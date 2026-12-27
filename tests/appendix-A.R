# Appendix A. Check the normalized joint density for two group-specific
# Laplace rates, including a zero shift and a nonzero shift.
lp <- getFromNamespace(".bbq_lp17", "bbq")
G <- cbind(c(0, 0, 0), c(-1, 0, 0.5))
omega <- c(0.25, 1.4)
u <- 2.5
par <- list(beta0 = c(-1, 0, 1), gamma = G, omega_group = omega)
dat <- list(n = 4L, m = 3L, r = 2L, px = 0L, p_slope = 0L,
            tau_q = c(.25, .5, .75), y = 1:4, eta_offset = 0,
            H = cbind(c(0, 0, 1, 1), c(0, 0, 0, 1)),
            base_scale = 1, lambda_nc = 50, lambda_iq2 = 0,
            prior_code = 4L, adaptive_gamma = 0L, lambda_lasso2_fixed = u,
            beta0_loc = 0, beta0_scale = 1)
a <- nrow(G) + 0.5
expected <- sum(a * log(u / 4) - lgamma(a) - nrow(G) * log(2) -
                1.5 * log(omega) - u / (4 * omega) - omega * colSums(abs(G)))
stopifnot(isTRUE(all.equal(lp(par, dat)$lp_gamma, expected)))
dat$adaptive_gamma <- 1L
dat$lambda_lasso2_a <- 1.6
dat$lambda_lasso2_b <- 0.7
dat$lambda_lasso2_fixed <- 4
par$lambda_lasso2 <- u
expected <- expected + dgamma(u, 1.6, rate = 0.7, log = TRUE)
stopifnot(isTRUE(all.equal(lp(par, dat)$lp_gamma, expected)))
