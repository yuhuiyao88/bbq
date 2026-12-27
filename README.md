<h1 align="center">
  When Both Center and Spread Move:<br>
  <sub>Bayesian Bi-aspect Quantile Based Retrospective<br>
  Changepoint Detection in Individual Autocorrelated Data</sub>
</h1>

Use `bbq` to find when the center or spread of a time series changed.
It fits the lower quartile, median and upper quartile together. It uses
the first `w` observations as a reference, checks the remaining observations
in blocks of length `l`, and estimates a change time within each flagged block.

## Install

```r
# Run install.packages("remotes") first if needed.
remotes::install_github("yuhuiyao88/bbq")
library(bbq)
```

The first fit compiles a Stan model and needs a working C++ toolchain.
Install `ggplot2` to use the plotting functions.

## Find a change

This example creates 240 observations with a higher mean starting at
observation 161. The first 40 observations form the reference period.
The next 200 observations form ten blocks of 20.

```r
set.seed(42)
y <- rnorm(240)
y[161:240] <- y[161:240] + 1.5

out <- bbq(y, l = 20, w = 40, prior = "spike_slab_lasso")
out$settings[c("lambda_iq", "shrinkage")]

det <- out$detection
blocks <- det$tests$qss$ui$raw
blocks
det$detected_blocks$signal_obs[blocks]
det$tests$qss$ui$cells$raw[, blocks, drop = FALSE]
```

`blocks` contains block numbers. The entries in `signal_obs` are
observation numbers. The rows of the cell matrix show whether the
median (location) or interquartile range (spread) triggered the signal.
An empty set of blocks means the selected rule found no change.
For shifts in the individual quantiles, inspect `det$tests$quantile$ui$raw`.

```r
plotQuantileProcess(out$fit, detection = det, basis = "qss")
plotQSSProcess(out$fit, detection = det)
plotGammaHeatmap(out$fit, detection = det, basis = "qss")
```

## Run individual steps

| Function | What it does |
| --- | --- |
| `bbqDesign()` | Builds the block indicators for sustained or isolated shifts. |
| `bbqTune()` | Compares penalty settings on odd and even observations. The first row has the lowest validation loss. |
| `bbqFit()` | Fits the full series at the chosen settings. |
| `bbqDetect()` | Flags blocks, identifies the affected quantities and estimates change times. |

Set `ar1 = TRUE` to allow first-order dependence. Use the same setting
in tuning and fitting. By default, the model assumes independent errors.

```r
cv <- bbqTune(y, l = 20, w = 40, prior = "spike_slab_lasso")
fit <- bbqFit(y, l = 20, w = 40, prior = "spike_slab_lasso",
              lambda_iq = cv$lambda_iq[1],
              shrinkage = cv[[attr(cv, "shrinkage_arg")]][1])
det <- bbqDetect(fit, l = 20, w = 40)
```

`lambda_iq` controls the penalty on differences between adjacent quantiles.
`shrinkage` sets the spike standard deviation for the two spike-and-slab
priors and the gamma rate for the LASSO priors.

## Check how posterior draws were obtained

The default fit estimates the posterior mode (MAP). It uses Laplace draws
when the negative Hessian is positive definite. If the first check fails,
the package recomputes the Hessian once using Richardson extrapolation
at the same estimate. If the final estimate has eigenvalues of both signs,
Stan starts adaptive NUTS sampling at the MAP. Other unresolved curvature
failures stop the fit. Set `map_hessian = FALSE` for a MAP fit without draws.

For the NUTS fallback, `fit$fit_method` is `"map_mcmc"` and
`fit$map$hessian_method` is `"indefinite"`. Review `fit$map$nuts` and
Stan's warnings. The number of retained draws is
`chains * (iter - warmup)`. A single chain cannot assess convergence
between chains.

`bbqDetect()` and `getEta()` accept either source of draws. To inspect
the shift draws after a fallback, use
`rstan::extract(fit$fit, pars = "gamma")$gamma`.
In that case `fit$laplace_samples` is `NULL`.
