# Test the same selector as the MAP fit, without compiling a model.
pick <- getFromNamespace(".bbq_select_hessian", "bbq")
steps <- numeric()
record <- function(h) steps <<- c(steps, h)
ordinary <- pick(function(h) { record(h); -diag(2) }, 2L)
stopifnot(identical(steps, 1e-3), identical(ordinary$method, "optimHess"),
          identical(ordinary$hessian, -diag(2)))

# The gradient of -x^2/2 + 5e5*x^4 has derivative -1 at zero.
# The default centered difference gives +1. Richardson cancels its h^2 error.
steps <- numeric()
retry <- pick(function(h) {
  record(h)
  stats::optimHess(0, function(x) -x^2/2 + 5e5*x^4,
                   function(x) -x + 2e6*x^3,
                   control = list(fnscale = -1, ndeps = h))
}, 1L)
stopifnot(identical(steps, c(1e-3, 5e-4)), retry$method == "Richardson",
          isTRUE(all.equal(as.numeric(retry$hessian), -1)))

# A failed first evaluation requires two finite smaller-step estimates.
for (bad in list(NULL, matrix(Inf), matrix(NA_real_), matrix(0, 0, 0), "error")) {
  recovered <- pick(function(h) {
    if (h < 1e-3) return(matrix(-3))
    if (identical(bad, "error")) stop("default numerical derivative failed")
    bad
  }, 1L)
  stopifnot(recovered$method == "Richardson", recovered$hessian[1, 1] == -3)
}

# Indefinite curvature can request NUTS only through a fitted Stan model.
# A bare Hessian cannot be used to manufacture Laplace draws.
no_draws <- function(expr) inherits(try(force(expr), silent = TRUE), "try-error")
par <- list(par = c("beta0[1]" = 0, "beta0[2]" = 0, "lambda_lasso2[1]" = 1))
Kbad <- diag(c(-1, -1, 1))
steps <- numeric()
bad <- pick(function(h) { record(h); Kbad }, 3L)
stopifnot(identical(steps, c(1e-3, 5e-4)), identical(bad$method, "indefinite"),
          is.null(bad$hessian),
          no_draws(bbq::getLaplaceSamples(par, Kbad, n_samples = 10L)))
# An initially indefinite matrix can still give an ordinary Laplace fit.
fixed <- pick(function(h) if (h == 1e-3) Kbad else -diag(3L), 3L)
stopifnot(fixed$method == "Richardson", all(eigen(-fixed$hessian)$values > 0))
# A failed retry must not invent mixed signs in a singular matrix.
asym <- Kbad
asym[1, 2] <- 1
for (H in list(asym, diag(c(-1, -1, 0)), diag(c(-1, -1, NA_real_)))) {
  stopifnot(no_draws(pick(function(h) H, 3L)),
            no_draws(bbq::getLaplaceSamples(par, H, n_samples = 10L)))
}

# No eigenvalue floor or ridge. Keep uncertainty from the full inverse.
K <- matrix(c(2, 0, 1, 0, 3, 0, 1, 0, 2), 3L)
draw <- bbq::getLaplaceSamples(par, -K, n_samples = 20L, seed = 71L)
set.seed(71L)
expected <- matrix(stats::rnorm(40L), 20L) %*% chol(solve(K)[1:2,1:2])
stopifnot(isTRUE(all.equal(draw$beta[,,1], expected, check.attributes = FALSE)))
