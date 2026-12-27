# bbq 0.1.10

MAP fits still use Laplace draws when the negative Hessian passes the
positive-definiteness check, including after the Richardson retry. If both
attempts fail and the last curvature estimate has eigenvalues of both
signs, the fitted MAP now initializes adaptive Stan NUTS. The model,
optimizer, MAP coefficients and function arguments are unchanged.
Missing, asymmetric or singular estimates without evidence of mixed signs
still stop the fit. Direct calls to getLaplaceSamples remain Laplace-only.

The fallback returns fit_method = "map_mcmc", map$hessian_method =
"indefinite", a stanfit in fit, and NULL for hessian and laplace_samples.
Check map$nuts for the number of retained draws, divergences, depth hits,
maximum R-hat and minimum bulk and tail ESS. The last three are unavailable
with one chain. The existing chains, iter, warmup and control settings
govern sampling. n_draws applies to Laplace only. One chain with 1500
iterations and 500 warmup iterations retains 1000 draws.

The score-based AR(1) change-date calculation now accepts the list of
coefficients returned by explicit map_mcmc fits as well as a flat MAP.

# bbq 0.1.9

The MAP workflow now checks the full negative Hessian before generating
Laplace draws. It evaluates the same centered differences of Stan gradients
as RStan's optimHess call at the unconstrained MAP, without the Jacobian
adjustment. If that matrix is unavailable or its negative is not positive
definite, the fit tries one Richardson extrapolation at the same estimate.

The default step is 0.001. With finite differences H(h) and H(h/2), the
retry uses (4 H(h/2) - H(h)) / 3. If the default step could not be evaluated,
the retry uses 0.0005 and 0.00025. A positive definite result is a numerical
check and cannot establish differentiability at a penalty kink.

A successful MAP fit with draws records the accepted method in
`fit$map$hessian_method`. The values are `optimHess` and `Richardson`.
If neither method succeeds the fit stops before drawing. The covariance
comes from the inverse of the full negative Hessian. The former ridge,
generalized inverse and eigenvalue flooring have been removed from Laplace
sampling. This changes seeded draws across versions even for valid fits.
Use the same package version when comparing seeded runs.

The package adds no new arguments. Existing MAP-only tuning and explicitly
selected MCMC workflows keep their previous behavior.
