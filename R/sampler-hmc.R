##' Create a Hamiltonian Monte Carlo sampler, implemented using the
##' leapfrog algorithm.
##'
##' @title Create HMC
##'
##' @param epsilon The step size of the HMC steps
##'
##' @param n_integration_steps The number of HMC steps per step
##'
##' @param vcv An optional variance-covariance matrix, used as the
##'   *inverse mass matrix* (the "metric") of the sampler.  This
##'   should be an estimate of the posterior variance-covariance of
##'   the parameters, for example the inverse of the Hessian of the
##'   negative log density at the mode, or the empirical covariance of
##'   draws from a pilot chain.  The default (`NULL`) uses an identity
##'   matrix, which works well only when all parameters have similar
##'   posterior scales and are not strongly correlated.
##'
##'   Using `vcv` is equivalent to "whitening" the parameters: writing
##'   \eqn{\theta = L u} where \eqn{L L^T} is `vcv` and running HMC
##'   with an identity metric on \eqn{u}.  When `vcv` matches the
##'   posterior covariance, the posterior of \eqn{u} has roughly unit
##'   scale in every direction, so a single step size `epsilon` suits
##'   all parameters, and a good choice of `epsilon` depends mainly on
##'   the number of parameters rather than on their scales.
##'
##'   The matrix applies on the scale on which HMC moves, which is not
##'   always the scale of the model's parameters.  Parameters with a
##'   lower bound only (e.g., \eqn{(0, \infty)}) are sampled on the
##'   scale of `log(x - lower)` and parameters bounded on both sides
##'   on a logit scale; for these parameters `vcv` must describe the
##'   posterior on the transformed scale.  Unbounded parameters are
##'   not transformed.
##'
##'   Versions of monty before 0.4.15 used `vcv` only to draw the
##'   momentum, which did not leave the posterior invariant for any
##'   `vcv` other than the identity.
##'
##' @param debug Logical, indicating if we should save all
##'   intermediate points and their gradients.  This will add a vector
##'   "history" to the details after the integration.  This *will*
##'   slow things down though as we accumulate the history
##'   inefficiently.
##'
##' @return A `monty_sampler` object, which can be used with
##'   [monty_sample]
##'
##' @export
monty_sampler_hmc <- function(epsilon = 0.015, n_integration_steps = 10,
                              vcv = NULL, debug = FALSE) {
  if (!is.null(vcv)) {
    check_vcv(vcv, call = environment())
  }
  assert_scalar_size(n_integration_steps, allow_zero = FALSE)
  assert_scalar_numeric(epsilon)
  assert_scalar_logical(debug)

  control <- list(epsilon = epsilon,
                  n_integration_steps = n_integration_steps,
                  vcv = vcv,
                  debug = debug)

  properties <- monty_sampler_properties(
    allow_multiple_parameters = TRUE,
    requires_gradient = TRUE,
    requires_deterministic = TRUE)

  monty_sampler("Hamiltonian Monte Carlo",
                "monty_sampler_hmc",
                control,
                sampler_hmc_initialise,
                sampler_hmc_step,
                sampler_hmc_dump,
                sampler_hmc_combine,
                sampler_hmc_restore,
                sampler_hmc_details,
                properties = properties)
}


sampler_hmc_initialise <- function(state_chain, control, model, rng) {
  pars <- state_chain$pars
  list(transform = hmc_transform(model, pars),
       metric = hmc_metric(control, model, pars),
       history = hmc_history_recorder(control, pars))
}


sampler_hmc_step <- function(state_chain, state_sampler, control, model, rng) {
  ## Gradient of the log density with respect to the unconstrained
  ## parameters theta, premultiplied by the inverse mass matrix so
  ## that it can be added directly to the velocity 'v'.
  metric <- state_sampler$metric
  gradient <- function(x) {
    metric$scale_gradient(state_sampler$transform$deriv(x) * model$gradient(x))
  }

  pars <- state_chain$pars
  theta <- state_sampler$transform$model2rn(pars)

  if (control$debug) {
    state_sampler$history$add(0, pars)
  }

  ## We work with the velocity v = M^{-1} p rather than the momentum
  ## p, where M^{-1} is the inverse mass matrix (the 'vcv'); see
  ## hmc_metric() for details.
  v <- metric$sample_velocity(rng)

  ## Compute kinetic energy at the start; we'll compare with this later at
  ## the acceptance test.
  energy0 <- metric$kinetic_energy(v)

  ## Make a half step for momentum at the beginning
  v <- v + control$epsilon * gradient(pars) / 2

  for (i in seq_len(control$n_integration_steps)) {
    ## Make a full step for the position
    theta <- theta + control$epsilon * v
    pars <- state_sampler$transform$rn2model(theta)
    ## Make a full step for the momentum, except at end of trajectory
    if (i != control$n_integration_steps) {
      v <- v + control$epsilon * gradient(pars)
    }
    if (control$debug) {
      state_sampler$history$add(i, pars)
    }
  }

  ## Make a half step for momentum at the end.
  v <- v + control$epsilon * gradient(pars) / 2

  ## Some treatments would negate momentum at end of trajectory to
  ## make the proposal symmetric by setting `v <- -v` but
  ## this is not actually needed in practice because we never
  ## reference v again.

  density_next <- model$density(pars)
  energy_next <- metric$kinetic_energy(v)

  ## Accept or reject the state at end of trajectory, returning
  ## either the position at the end of the trajectory or the initial
  ## position
  u <- monty_random_real(rng)
  accept <- u < exp(density_next - state_chain$density + energy0 - energy_next)

  if (control$debug) {
    state_sampler$history$complete(accept)
  }

  update_state(state_chain, pars, density_next, accept, model)
}


sampler_hmc_dump <- function(state, control) {
  history <- state$history$dump()
  if (length(history) == 0) {
    return(NULL)
  }
  history
}


sampler_hmc_combine <- function(state, control) {
  if (all(vlapply(state, is.null))) {
    return(NULL)
  }

  join <- function(name, ...) {
    array_bind(arrays = lapply(state, "[[", name), ...)
  }

  ## With the parallel tempering algorithm we already have more than
  ## one chain worth and we need to combine differently, pushing the
  ## apparent chain (which really means rung) *before* the state.  We
  ## need to do this at combine, rather than dump, because the dump is
  ## also used in the simultaneous sampler.
  is_parallel_tempering <- ncol(state[[1]]$accept) > 1
  if (is_parallel_tempering) {
    pars <- aperm(join("pars", on = 5), c(1, 2, 4, 3, 5))
    accept <- aperm(join("accept", on = 3), c(2, 1, 3))
  } else {
    pars <- join("pars", on = 4)
    accept <- join("accept", on = 2)
  }

  list(pars = pars, accept = accept)
}


sampler_hmc_restore <- function(chain_id, state_chain, state_sampler, control,
                                model) {
  pars <- state_chain$pars

  if (is.null(state_sampler)) {
    history <- NULL
  } else {
    is_parallel_tempering <- length(dim(state_sampler$accept)) > 2
    if (is_parallel_tempering) {
      history <- list(
        pars = state_sampler$pars[, , , , chain_id, drop = FALSE],
        accept = state_sampler$accept[, , chain_id, drop = FALSE])
    } else {
      history <- list(
        pars = state_sampler$pars[, , , chain_id, drop = FALSE],
        accept = state_sampler$accept[, chain_id, drop = FALSE])
    }
  }
  list(transform = hmc_transform(model, pars),
       metric = hmc_metric(control, model, pars),
       history = hmc_history_recorder(control, pars, history))
}


sampler_hmc_details <- function(state, control) {
  state
}


## The metric (inverse mass matrix) for HMC.
##
## Write Sigma for the inverse mass matrix (the user's 'vcv', or the
## identity if none was given).  Rather than the momentum p ~ N(0,
## Sigma^{-1}) we track the velocity v = Sigma p, so that
##
##   v ~ N(0, Sigma)                  (sample_velocity)
##   v <- v + epsilon * Sigma g / 2   (half step; scale_gradient)
##   theta <- theta + epsilon * v     (full position step)
##   K(v) = v' Sigma^{-1} v / 2       (kinetic_energy)
##
## where g is the gradient of the log density with respect to theta.
## With Sigma = L L', these are the leapfrog updates for identity-metric
## HMC on u = L^{-1} theta, mapped back through theta = L u: the
## velocity of u is w = L^{-1} v, its update w + epsilon L' g / 2
## becomes v + epsilon L L' g / 2, and |w|^2 / 2 = v' Sigma^{-1} v / 2.
## Using 'vcv' is therefore the same as whitening the model by L.
##
## Returns a list of three functions:
##
## * sample_velocity(rng): draw a velocity (vector, or matrix with one
##   column per parameter set)
## * scale_gradient(g): compute Sigma g
## * kinetic_energy(v): compute v' Sigma^{-1} v / 2 (one value per
##   parameter set)
hmc_metric <- function(control, model, pars) {
  if (is.null(control$vcv)) {
    n_pars <- length(model$parameters)
    return(list(
      sample_velocity = function(rng) monty_random_n_normal(n_pars, 0, 1, rng),
      scale_gradient = identity,
      kinetic_energy = hmc_kinetic_energy))
  }

  ## This returns either an n x n matrix (one parameter set) or an
  ## n x n x m array (m parameter sets, e.g., parallel tempering or
  ## simultaneous sampling); 'vcv' has been checked to be symmetric
  ## and positive definite so can be inverted.
  vcv <- sampler_validate_vcv(control$vcv, pars)

  if (length(dim(vcv)) == 2) {
    precision <- solve(vcv)
    scale_gradient <- function(g) {
      if (is.matrix(g)) vcv %*% g else drop(vcv %*% g)
    }
    kinetic_energy <- function(v) {
      if (is.matrix(v)) {
        colSums(v * (precision %*% v)) / 2
      } else {
        sum(v * drop(precision %*% v)) / 2
      }
    }
  } else {
    ## One matrix per parameter set; parameter sets are in columns of
    ## 'g' and 'v'.
    n_sets <- dim(vcv)[[3]]
    precision <- array(
      vapply(seq_len(n_sets), function(i) solve(vcv[, , i]), vcv[, , 1]),
      dim(vcv))
    n_pars <- nrow(vcv)
    ## Assign into 'g' (and reshape 'v') so that the single-parameter
    ## case keeps one row per parameter and one column per set.
    scale_gradient <- function(g) {
      g[] <- vapply(seq_len(n_sets), function(i) drop(vcv[, , i] %*% g[, i]),
                    numeric(n_pars))
      g
    }
    kinetic_energy <- function(v) {
      v <- matrix(v, n_pars)
      vapply(seq_len(n_sets),
             function(i) sum(v[, i] * drop(precision[, , i] %*% v[, i])) / 2,
             numeric(1))
    }
  }

  list(sample_velocity = make_rmvnorm(vcv),
       scale_gradient = scale_gradient,
       kinetic_energy = kinetic_energy)
}


hmc_transform <- function(model, pars) {
  multiple_parameters <- length(dim2(pars)) > 1
  hmc_transform_fn(model$domain, multiple_parameters)
}


hmc_transform_fn <- function(domain, multiple_parameters) {
  lower <- domain[, 1]
  upper <- domain[, 2]

  is_bounded <- is.finite(lower) & is.finite(upper)
  is_semi_infinite <- is.finite(lower) & upper == Inf
  is_infinite <- lower == -Inf & upper == Inf
  unknown <- !(is_bounded | is_semi_infinite | is_infinite)
  if (any(unknown)) {
    ## This is not very likely to be thrown
    cli::cli_abort("Unhandled domain type for parameter {which(unknown)}")
  }

  ## Save finite bounds for later:
  a <- lower[is_bounded]
  b <- upper[is_bounded]

  if (multiple_parameters) {
    rn2model <- function(theta) {
      theta[is_semi_infinite, ] <-
        lower[is_semi_infinite] + exp(theta[is_semi_infinite, ])
      theta[is_bounded, ] <- ilogit_bounded(theta[is_bounded, ], a, b)
      theta
    }

    model2rn <- function(x) {
      x[is_semi_infinite, ] <-
        log(x[is_semi_infinite, ] - lower[is_semi_infinite])
      x[is_bounded, ] <- logit_bounded(x[is_bounded, ], a, b)
      x
    }

    ## Derivative of rn2model, as a multiplier to f'(x); we pass in
    ## model parameters here, not R^n space.
    deriv <- function(x) {
      ret <- matrix(1, nrow(x), ncol(x))
      ## Here we want
      ## d/dtheta f(exp(theta)) -> exp(theta) f'(exp(theta))
      ##                        -> x f'(x)
      ret[is_semi_infinite, ] <- x[is_semi_infinite, ]
      ## See below, this one is a bit harder
      ret[is_bounded, ] <- dilogit_bounded(x[is_bounded, ], a, b)
      ret
    }
  } else {
    rn2model <- function(theta) {
      theta[is_semi_infinite] <-
        lower[is_semi_infinite] + exp(theta[is_semi_infinite])
      theta[is_bounded] <- ilogit_bounded(theta[is_bounded], a, b)
      theta
    }

    model2rn <- function(x) {
      x[is_semi_infinite] <- log(x[is_semi_infinite] - lower[is_semi_infinite])
      x[is_bounded] <- logit_bounded(x[is_bounded], a, b)
      x
    }

    ## Derivative of rn2model, as a multiplier to f'(x); we pass in
    ## model parameters here, not R^n space.
    deriv <- function(x) {
      ret <- numeric(length(x))
      ## d/dtheta theta -> 1
      ret[is_infinite] <- 1
      ## Here we want
      ## d/dtheta f(exp(theta)) -> exp(theta) f'(exp(theta))
      ##                        -> x f'(x)
      ret[is_semi_infinite] <- x[is_semi_infinite]
      ## See below, this one is a bit harder
      ret[is_bounded] <- dilogit_bounded(x[is_bounded], a, b)
      ret
    }
  }

  list(
    ## Transform from R^n into the model space
    rn2model = rn2model,
    ## Transform from model space to R^n
    model2rn = model2rn,
    ## Derivative of rn2model, as a multiplier to f'(x); we pass in
    ## model parameters here, not R^n space.
    deriv = deriv)
}


## Convert (0, 1) or (a, b) to (-Inf, Inf)
##
## Typically this is model -> R^n
logit_bounded <- function(x, a, b) {
  p <- (x - a) / (b - a)
  log(p / (1 - p))
}


## Convert (-Inf, Inf) to (0, 1) or (a, b)
##
## Typically this is R^n -> model
ilogit_bounded <- function(theta, a, b) {
  p <- exp(theta) / (1 + exp(theta))
  p * (b - a) + a
}


## The chain rule is d/dtheta f(g(theta)) -> g(theta) f'(g(theta))
##
## our g is the translation theta -> x which is
##
## >  a + (b - a) exp(theta) / (1 + exp(theta))
##
## The derivative of this with respect to theta:
##
## > (b - a) exp(theta) / (exp(theta) + 1)^2
##
## Substituting the theta -> x transformation log((x - a) / (b - x)) into this
##
## > (b - a) exp(log((x - a) / (b - x))) / (exp(log((x - a) / (b - x))) + 1)^2
## > (a - x) * (b - x) / (a - b)
##
## In the case a = 0, b = 1 we get x * (1 - x) which we expect
##
## https://en.wikipedia.org/wiki/Logistic_function#Derivative
dilogit_bounded <- function(x, a, b) {
  (a - x) * (b - x) / (a - b)
}


hmc_kinetic_energy <- function(v) {
  if (length(dim(v)) < 2) {
    sum(v^2) / 2
  } else {
    colSums(v^2) / 2
  }
}


hmc_history_recorder <- function(control, pars, history = NULL) {
  if (!control$debug) {
    return(list(add = function(i, pars) NULL,
                complete = function(accept) NULL,
                details = function() NULL,
                dump = function() NULL))
  }

  if (length(dim2(pars)) > 1) {
    n_pars <- nrow(pars)
    n_sets <- ncol(pars)
  } else {
    n_pars <- length(pars)
    n_sets <- 1
  }
  n_integration <- control$n_integration_steps + 1L

  env <- new.env(parent = emptyenv())
  if (is.null(history)) {
    env$pars <- numeric()
    env$accept <- logical()
  } else if (n_sets == 1) {
    env$pars <- as.vector(history$pars)
    env$accept <- as.vector(history$accept)
  } else {
    is_parallel_tempering <- length(dim(history$accept)) > 2
    if (is_parallel_tempering) {
      env$pars <- as.vector(aperm(history$pars, c(1, 3, 2, 4, 5)))
      env$accept <- as.vector(history$accept)
    } else {
      env$pars <- as.vector(aperm(history$pars, c(1, 4, 2, 3)))
      env$accept <- as.vector(t(history$accept))
    }
    
  }

  add <- function(i, pars) {
    if (i == 0) {
      env$curr <- array(NA_real_, c(n_pars, n_sets, n_integration))
    }
    env$curr[, , i + 1L] <- pars
  }

  complete <- function(accept) {
    env$pars <- c(env$pars, env$curr)
    env$accept <- c(env$accept, accept)
  }

  dump <- function() {
    n_mcmc <- length(env$accept) / n_sets
    pars <- array(env$pars, c(n_pars, n_sets, n_integration, n_mcmc))
    pars <- aperm(pars, c(1, 3, 4, 2))
    list(pars = pars,
         accept = matrix(env$accept, ncol = n_sets, byrow = TRUE))
  }

  list(add = add,
       complete = complete,
       dump = dump)
}
