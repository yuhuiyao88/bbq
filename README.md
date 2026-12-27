# BBQ: Bayesian bi-aspect quantile change-point detection for retrospective (Phase I) monitoring

Bayesian bi-aspect quantile (BBQ) change-point detection for retrospective
(Phase I) monitoring of individual autocorrelated observations, as described in
the manuscript *A Bayesian Bi-aspect Quantile Change-Point Detection Method for
Retrospective Location and Scale in Individual Autocorrelated Data*.

The three quantile levels (0.25, 0.50, 0.75) are modeled jointly by Bayesian
multiple quantile regression with a block shift design, a smoothed score
likelihood, non-crossing and interquantile penalties, and a sparsity-inducing
prior on the shift coefficients. The posterior is summarized by its mode and a
Hessian-based Laplace approximation. Decorrelated union-intersection statistics
then flag shifted blocks on the quantile (Q) basis and on the location (median)
and scale (IQR) basis (QSS), each change is localized within its block, and the
cells responsible are identified.

## Posterior draws after MAP

When the negative Hessian is positive definite, `bbqFit()` uses Laplace
draws. It retries a failed Hessian check once with Richardson extrapolation.
If the curvature is still indefinite, Stan NUTS starts at the same MAP and
adapts its own metric. No second optimization is required. This fallback
affects only uncertainty propagation. MAP-only fits with `map_hessian = FALSE`
still skip all draws.

The fallback sets `fit$fit_method` to `"map_mcmc"` and
`fit$map$hessian_method` to `"indefinite"`. Use `bbqDetect(fit, ...)` and
`getEta(fit)` as usual. Inspect `fit$map$nuts` and Stan's warnings before
using a result. For direct access to the shift draws, use
`rstan::extract(fit$fit, pars = "gamma")$gamma` on a fallback fit.
`fit$laplace_samples` is empty in that case. The existing MCMC settings
determine the draw count, with `chains * (iter - warmup)` retained.
One chain cannot establish between-chain convergence.

## Installation

```r
# install.packages("remotes")
remotes::install_github("yuhuiyao88/bbq")
```

The package compiles its Stan model on first use in each R session (a few minutes).

## The manuscript workflow

| Manuscript | Function |
|---|---|
| Sec. 2.1, design shift matrix | `bbqDesign()` |
| Sec. 2.5, order-preserved cross-validation (Eq. 18) over the Sec. 4 grid | `bbqTune()` |
| Secs. 2.2-2.4, MAP fit with Laplace draws (Eqs. 5-17) | `bbqFit()` |
| Sec. 3, decorrelated UI detection and localization (Eqs. 20-25) | `bbqDetect()` |
| Steps 1-6 end to end | `bbq()` |
| Figures 6-8 | `plotQuantileProcess()`, `plotQSSProcess()`, `plotGammaHeatmap()` |

```r
library(bbq)   # the Stan model compiles on the first fit of each session

# Synthetic AR(1) series generated as in the reference setting P05 of
# Section 4.1: phi = 0.5, T = 365, l = 30, w = 30, stationary start, scaled to
# unit marginal variance, and a location shift of 1.0002 in the innovations
# (total-variation distance 0.383) from observation 292 = 0.8 T onward.
set.seed(2026)
n <- 365; phi <- 0.5; ar_sd <- 1 / sqrt(1 - phi^2)
s <- rnorm(n); s[292:n] <- s[292:n] + 1.0002
y <- numeric(n); y[1] <- rnorm(1, 0, ar_sd)
for (t in 2:n) y[t] <- phi * y[t - 1] + s[t]
y <- y / ar_sd

# End to end (Steps 1-6): cross-validation over the Section 4 grid, refit of
# the selected configuration on all T observations, and detection, with the
# AR(1) error (ar1 = TRUE) and the post-LASSO pilot for the Eq. (12) bandwidth.
out <- bbq(y, l = 30, w = 30, prior = "spike_slab_lasso",
           ar1 = TRUE, bw_pilot = "post_lasso")
out$settings[c("lambda_iq", "shrinkage")]   # selected by Eq. (18): lambda_iq = 10, spike sd = 0.1
det <- out$detection
det$tests$qss$ui$raw                        # OOC blocks on the QSS basis (Eq. 21): 10
det$tests$qss$ui$cells$raw[, det$tests$qss$ui$raw, drop = FALSE]   # location cell only
det$detected_blocks$signal_obs[det$tests$qss$ui$raw]               # localized change-point (Eq. 25): 303
det$tests$qss$overall_ui_p                  # overall UI p-value (Eq. 22): 0.042

# Figures 6-8 for the QSS basis
plotQuantileProcess(out$fit, detection = det, basis = "qss")
plotQSSProcess(out$fit, detection = det)
plotGammaHeatmap(out$fit, detection = det, basis = "qss")
```

The same steps one at a time; `bbqTune` sorts the grid by validation loss, so
row 1 is the selected configuration, and the results are identical to `bbq()`:

```r
cv  <- bbqTune(y, l = 30, w = 30, prior = "spike_slab_lasso",
               ar1 = TRUE, bw_pilot = "post_lasso")
fit <- bbqFit(y, l = 30, w = 30, prior = "spike_slab_lasso",
              lambda_iq = cv$lambda_iq[1], shrinkage = cv[[attr(cv, "shrinkage_arg")]][1],
              ar1 = TRUE, bw_pilot = "post_lasso")
det <- bbqDetect(fit, l = 30, w = 30)
```

Blocks 9 and 10 cover observations 271-300 and 301-330. The shift starts at
observation 292, near the end of block 9; it is flagged in block 10 and
localized at observation 303. The selected configuration and the localized
point can differ slightly across platforms and Stan toolchains. The end-to-end
run takes a few minutes on a laptop, most of it the 20 cross-validation
configurations. Without `ar1 = TRUE` the model assumes i.i.d. errors, and the
default `bw_pilot = "v_lag"` reproduces the earlier bandwidth pilot.

The shrinkage hyperparameter is the spike standard deviation for
`"spike_slab"` and `"spike_slab_lasso"`, and the gamma hyperprior rate
`b_lambda` for `"lasso"`, `"group_lasso"`, `"het_group_lasso"` and
`"adaptive_lasso"`. `lambda_iq` is the interquantile weight of Eq. (15). All
functions take a `seed` (default 1), so repeated runs give identical results.
