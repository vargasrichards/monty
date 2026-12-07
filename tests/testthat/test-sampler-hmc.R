test_that("can run hmc", {
  m <- monty_example("gaussian", diag(2))
  sampler <- monty_sampler_hmc(epsilon = 0.1, n_integration_steps = 10)
  set.seed(1)
  res <- monty_sample(m, sampler, 2000)
  ## We'll need some long tests here at some point!
  pars <- t(array_drop(res$pars, 3))
  expect_equal(cov(unname(pars)), diag(2), tolerance = 0.2)
})


test_that("can run hmc on banana shaped model", {
  m <- monty_example("banana")
  sampler <- monty_sampler_hmc(epsilon = 0.1, n_integration_steps = 10)
  set.seed(1)
  res <- monty_sample(m, sampler, 2000)
  ## We'll need some long tests here at some point!
  pars <- t(array_drop(res$pars, 3))
  expect_equal(abs(mean(pars[, 2])) < 0.2, TRUE)
  expect_equal(abs(mean(pars[, 1]) - 1) < 0.4, TRUE)
  expect_equal(abs(cor(pars[, 1], pars[, 2])) < 0.3, TRUE)
})


test_that("can output debug traces", {
  m <- monty_example("gaussian", diag(2))

  set.seed(1)
  sampler1 <- monty_sampler_hmc(epsilon = 0.1, n_integration_steps = 10)
  res1 <- monty_sample(m, sampler1, 30, n_chains = 2)

  set.seed(1)
  sampler2 <- monty_sampler_hmc(epsilon = 0.1, n_integration_steps = 10,
                                  debug = TRUE)
  res2 <- monty_sample(m, sampler2, 30, n_chains = 2)

  expect_null(res1$details)
  expect_equal(names(res2$details), c("pars", "accept"))
  expect_equal(res2$details$accept, matrix(TRUE, 30, 2))

  debug_pars <- res2$details$pars
  expect_equal(dim(debug_pars), c(2, 11, 30, 2))
  expect_equal(debug_pars[, 1, 1, ], unname(res2$initial))
  expect_equal(debug_pars[, 1, -1, ], unname(res2$pars)[, -30, ])
  expect_equal(debug_pars[, 11, , ], unname(res2$pars))
})


test_that("can use custom vcv", {
  m <- monty_example("gaussian", diag(2))
  set.seed(1)
  sampler1 <- monty_sampler_hmc(epsilon = 0.1, n_integration_steps = 10)
  res1 <- monty_sample(m, sampler1, 30)

  set.seed(1)
  sampler2 <- monty_sampler_hmc(epsilon = 0.1, n_integration_steps = 10,
                                  vcv = diag(2))
  res2 <- monty_sample(m, sampler2, 30)
  expect_identical(res2, res1)

  set.seed(1)
  sampler3 <- monty_sampler_hmc(epsilon = 0.1, n_integration_steps = 10,
                                  vcv = diag(2) * 0.5)
  res3 <- monty_sample(m, sampler3, 30)
  expect_false(identical(res3, res1))
})


test_that("given vcv and parameters must be compatible", {
  m <- monty_example("gaussian", diag(2))
  set.seed(1)
  sampler <- monty_sampler_hmc(epsilon = 0.1, n_integration_steps = 10,
                                 vcv = diag(3))
  expect_error(
    monty_sample(m, sampler, 30),
    "Incompatible length parameters (2) and vcv (3)",
    fixed = TRUE)
})


test_that("can transform model parameters to R^n and back again", {
  transform <- hmc_transform_fn(cbind(rep(-Inf, 3), rep(Inf, 3)), FALSE)
  x <- c(0.1, 0.2, 0.3)
  expect_identical(transform$model2rn(x), x)
  expect_identical(transform$rn2model(x), x)
  expect_identical(transform$deriv(x), rep(1, 3))

  transform <- hmc_transform_fn(cbind(rep(0, 3), rep(Inf, 3)), FALSE)
  x <- c(0.5, 1.5, 2.5)
  expect_identical(transform$model2rn(x), log(x))
  expect_identical(transform$rn2model(log(x)), x)
  expect_identical(transform$deriv(x), x)

  lower <- c(0, 1, 2)
  upper <- c(1, 3, 6)
  transform <- hmc_transform_fn(cbind(lower, upper), FALSE)
  x <- c(0.5, 1.5, 2.5)
  expect_identical(transform$model2rn(x), logit_bounded(x, lower, upper))
  theta <- transform$model2rn(x)
  expect_equal(transform$rn2model(theta), x)
  expect_equal(transform$deriv(x), dilogit_bounded(x, lower, upper))

  ## A mixed case:
  transform <- hmc_transform_fn(cbind(c(-Inf, 0, 0), c(Inf, Inf, 1)), FALSE)
  x <- c(0.5, 0.6, 0.7)
  theta <- transform$model2rn(x)
  expect_equal(theta, c(0.5, log(0.6), logit_bounded(0.7, 0, 1)))
  expect_equal(transform$rn2model(theta), x)
  expect_equal(transform$deriv(x),
               c(1, 0.6, dilogit_bounded(0.7, 0, 1)))
})


test_that("multiple transforms at once are possible", {
  ## Same cases as above
  t1 <- hmc_transform_fn(cbind(rep(-Inf, 3), rep(Inf, 3)), FALSE)
  t2 <- hmc_transform_fn(cbind(rep(-Inf, 3), rep(Inf, 3)), TRUE)

  ## Pars come in with rows representing parameters and columns
  ## parameter sets.
  x <- matrix(runif(12), 3, 4)
  x1 <- x[, 1, drop = FALSE]

  expect_identical(t2$model2rn(x1), cbind(t1$model2rn(drop(x1))))
  expect_identical(t2$rn2model(x1), cbind(t1$rn2model(drop(x1))))
  expect_identical(t2$deriv(x1), cbind(t1$deriv(drop(x1))))
  expect_identical(t2$model2rn(x), apply(x, 2, t1$model2rn))
  expect_identical(t2$rn2model(x), apply(x, 2, t1$rn2model))
  expect_identical(t2$deriv(x), apply(x, 2, t1$deriv))

  t1 <- hmc_transform_fn(cbind(rep(0, 3), rep(Inf, 3)), FALSE)
  t2 <- hmc_transform_fn(cbind(rep(0, 3), rep(Inf, 3)), TRUE)
  x <- matrix(c(0.5, 1.5, 2.5), 3, 4) + runif(12) - 0.5
  x1 <- x[, 1, drop = FALSE]

  expect_identical(t2$model2rn(x1), cbind(t1$model2rn(drop(x1))))
  expect_identical(t2$rn2model(x1), cbind(t1$rn2model(drop(x1))))
  expect_identical(t2$deriv(x1), cbind(t1$deriv(drop(x1))))
  expect_identical(t2$model2rn(x), apply(x, 2, t1$model2rn))
  expect_identical(t2$rn2model(x), apply(x, 2, t1$rn2model))
  expect_identical(t2$deriv(x), apply(x, 2, t1$deriv))

  lower <- c(0, 1, 2)
  upper <- c(1, 3, 6)
  t1 <- hmc_transform_fn(cbind(lower, upper), FALSE)
  t2 <- hmc_transform_fn(cbind(lower, upper), TRUE)
  x <- matrix(c(0.5, 1.5, 2.5), 3, 4) + runif(12) - 0.5
  x1 <- x[, 1, drop = FALSE]

  expect_identical(t2$model2rn(x1), cbind(t1$model2rn(drop(x1))))
  expect_identical(t2$rn2model(x1), cbind(t1$rn2model(drop(x1))))
  expect_identical(t2$deriv(x1), cbind(t1$deriv(drop(x1))))
  expect_identical(t2$model2rn(x), apply(x, 2, t1$model2rn))
  expect_identical(t2$rn2model(x), apply(x, 2, t1$rn2model))
  expect_identical(t2$deriv(x), apply(x, 2, t1$deriv))

  ## A mixed case:
  t1 <- hmc_transform_fn(cbind(c(-Inf, 0, 0), c(Inf, Inf, 1)), FALSE)
  t2 <- hmc_transform_fn(cbind(c(-Inf, 0, 0), c(Inf, Inf, 1)), TRUE)
  x <- matrix(c(0.5, 0.6, 0.7), 3, 4) + runif(12) * 0.1 - 0.05
  expect_identical(t2$model2rn(x), apply(x, 2, t1$model2rn))
  expect_identical(t2$rn2model(x), apply(x, 2, t1$rn2model))
  expect_identical(t2$deriv(x), apply(x, 2, t1$deriv))
})


test_that("prevent weird distributions", {
  expect_error(
    hmc_transform_fn(cbind(rep(0, 3), c(1, Inf, -Inf))),
    "Unhandled domain type for parameter 3")
})


test_that("can continue hmc without debug", {
  m <- monty_example("gaussian", diag(2))

  set.seed(1)
  sampler <- monty_sampler_hmc(epsilon = 0.1, n_integration_steps = 10)
  res1 <- monty_sample(m, sampler, 30, n_chains = 3, restartable = TRUE)

  set.seed(1)
  res2a <- monty_sample(m, sampler, 10, n_chains = 3, restartable = TRUE)
  res2b <- monty_sample_continue(res2a, 20, restartable = TRUE)

  expect_equal(res2b, res1)
})


test_that("can continue hmc with debug", {
  m <- monty_example("gaussian", diag(2))

  set.seed(1)
  sampler <- monty_sampler_hmc(epsilon = 0.1, n_integration_steps = 10,
                                 debug = TRUE)
  res1 <- monty_sample(m, sampler, 30, n_chains = 3, restartable = TRUE)

  set.seed(1)
  res2a <- monty_sample(m, sampler, 10, n_chains = 3, restartable = TRUE)
  res2b <- monty_sample_continue(res2a, 20, restartable = TRUE)

  expect_equal(res2b, res1)
})


test_that("can't use hmc with models that lack gradients", {
  m <- monty_model(list(density = function(x) dnorm(x, log = TRUE),
                          parameters = "a"))
  sampler <- monty_sampler_hmc(epsilon = 0.1, n_integration_steps = 10)
  expect_error(
    monty_sample(m, sampler, 30, 1, n_chains = 3),
    "Hamiltonian Monte Carlo requires a gradient but 'model' does not provide")
})


test_that("can't use hmc with stochastic models", {
  set.seed(1)
  m <- ex_sir_filter_posterior()
  sampler <- monty_sampler_hmc(epsilon = 0.1, n_integration_steps = 10)
  expect_error(
    monty_sample(m, sampler, 30, n_chains = 3),
    "Hamiltonian Monte Carlo requires deterministic models, but 'model'")
})


test_that("can run hmc model simultaneously", {
  m <- monty_example("banana")
  sampler <- monty_sampler_hmc(epsilon = 0.1, n_integration_steps = 10)
  runner <- monty_runner_simultaneous()
  set.seed(1)
  res1 <- monty_sample(m, sampler, 200, n_chains = 3)
  set.seed(1)
  res2 <- monty_sample(m, sampler, 200, n_chains = 3, runner = runner)
  expect_equal(res1, res2)
})


test_that("can run hmc model simultaneously, with debug", {
  m <- monty_example("banana")
  sampler <- monty_sampler_hmc(epsilon = 0.1, n_integration_steps = 10,
                               debug = TRUE)
  runner <- monty_runner_simultaneous()
  set.seed(1)
  res1 <- monty_sample(m, sampler, 30, n_chains = 3)
  ## We don't yet do a good job of auto squashing the details.  I'll
  ## make this change in a future PR so it's more obvious (mrc-5293)
  res1$details <- observer_finalise_auto(res1$details)

  set.seed(1)
  res2 <- monty_sample(m, sampler, 30, n_chains = 3, runner = runner)
  expect_equal(res1, res2)
})


test_that("can continue a hmc model simultaneously, with debug", {
  m <- monty_example("banana")
  sampler <- monty_sampler_hmc(epsilon = 0.1, n_integration_steps = 10,
                                 debug = TRUE)
  runner <- monty_runner_simultaneous()
  set.seed(1)
  res1a <- monty_sample(m, sampler, 30, n_chains = 3, restartable = TRUE)
  res1b <- monty_sample_continue(res1a, 70)

  set.seed(1)
  res2a <- monty_sample(m, sampler, 30, n_chains = 3, restartable = TRUE,
                        runner = runner)
  res2b <- monty_sample_continue(res2a, 70)

  expect_equal(drop_runner(res1a), drop_runner(res2a))

  expect_equal(res1b, res2b)
  expect_equal(dim(res2b$details$pars), c(2, 11, 100, 3))
  expect_equal(dim(res2b$details$accept), c(100, 3))
})


test_that("hmc metric computes Sigma g and v' Sigma^-1 v / 2", {
  vcv <- matrix(c(4, 1.9, 1.9, 1), 2, 2)
  precision <- solve(vcv)
  g <- c(0.3, -1.2)
  v <- c(-0.7, 0.4)

  ## No vcv: identity metric
  metric <- hmc_metric(list(vcv = NULL), monty_example("gaussian", vcv),
                       c(0, 0))
  expect_identical(metric$scale_gradient(g), g)
  expect_identical(metric$kinetic_energy(v), sum(v^2) / 2)

  ## A single parameter set
  metric <- hmc_metric(list(vcv = vcv), monty_example("gaussian", vcv),
                       c(0, 0))
  expect_equal(metric$scale_gradient(g), drop(vcv %*% g))
  expect_equal(metric$kinetic_energy(v), drop(t(v) %*% precision %*% v) / 2)

  ## Several parameter sets, in columns, all sharing 'vcv'
  pars <- matrix(0, 2, 3)
  gm <- unname(cbind(g, 2 * g, -g))
  vm <- unname(cbind(v, -v, 3 * v))
  metric <- hmc_metric(list(vcv = vcv), monty_example("banana"), pars)
  expect_equal(metric$scale_gradient(gm), vcv %*% gm)
  expect_equal(metric$kinetic_energy(vm),
               diag(t(vm) %*% precision %*% vm) / 2)
})


test_that("hmc metric keeps one row per parameter with one parameter", {
  pars <- matrix(0, 1, 3)
  metric <- hmc_metric(list(vcv = matrix(4)), monty_dsl({a ~ Normal(0, 2)}),
                       pars)
  g <- matrix(c(1, -2, 3), 1, 3)
  expect_equal(metric$scale_gradient(g), 4 * g)
  expect_equal(metric$kinetic_energy(c(2, 4, -6)), c(2, 4, -6)^2 / 4 / 2)
})


test_that("hmc velocities have covariance vcv", {
  vcv <- matrix(c(4, 1.9, 1.9, 1), 2, 2)
  metric <- hmc_metric(list(vcv = vcv), monty_example("gaussian", vcv),
                       c(0, 0))
  rng <- monty_rng_create(seed = 1)
  v <- replicate(20000, metric$sample_velocity(rng))
  expect_equal(cov(t(v)), vcv, tolerance = 0.05)
})


test_that("hmc with vcv is identity-metric hmc on a whitened model", {
  ## A strongly correlated target with very different scales
  vcv <- matrix(c(4, 1.9, 1.9, 1), 2, 2)
  m <- monty_example("gaussian", vcv)

  ## Whiten by hand: x = L u with L L' = vcv.  We use the factor that
  ## monty uses to draw velocities, so that both samplers turn the
  ## same random numbers into the same trajectories.
  L <- t(chol_pivot(vcv))
  m_u <- monty_model(list(
    parameters = c("u1", "u2"),
    density = function(u) monty_model_density(m, drop(L %*% u)),
    gradient = function(u) {
      drop(crossprod(L, monty_model_gradient(m, drop(L %*% u))))
    }))

  x0 <- c(1, -0.5)
  set.seed(1)
  res_x <- monty_sample(m, monty_sampler_hmc(1.2, 3, vcv = vcv), 300,
                        initial = x0)
  set.seed(1)
  res_u <- monty_sample(m_u, monty_sampler_hmc(1.2, 3), 300,
                        initial = solve(L, x0))

  pars_x <- unname(array_drop(res_x$pars, 3))
  pars_u <- L %*% array_drop(res_u$pars, 3)
  ## The step size is large enough that some proposals are rejected,
  ## so that this tests the acceptance step as well as the trajectory
  accept <- diff(pars_x[1, ]) != 0
  expect_true(any(accept) && !all(accept))
  expect_equal(pars_x, pars_u, tolerance = 1e-10)
  expect_equal(res_x$density, res_u$density, tolerance = 1e-10)
})


test_that("hmc with a mismatched vcv still samples the target", {
  ## Before monty 0.4.15, 'vcv' only changed the momentum draw, and
  ## this chain had variances close to diag(vcv) rather than 1.
  m <- monty_example("gaussian", diag(2))
  sampler <- monty_sampler_hmc(epsilon = 0.2, n_integration_steps = 10,
                               vcv = diag(c(4, 0.25)))
  set.seed(1)
  res <- monty_sample(m, sampler, 4000)
  pars <- t(array_drop(res$pars, 3))
  expect_lt(max(abs(colMeans(pars))), 0.1)
  expect_equal(unname(apply(pars, 2, var)), c(1, 1), tolerance = 0.1)
})


test_that("vcv lets hmc sample a badly scaled target", {
  ## Standard deviations differ by a factor of 100.  With an identity
  ## metric, epsilon = 0.5 is unstable along the narrow direction and
  ## every proposal is rejected; with 'vcv' most are accepted.
  vcv <- matrix(c(100, 0.9, 0.9, 0.01), 2, 2)
  m <- monty_example("gaussian", vcv)
  acceptance <- function(res) mean(diff(array_drop(res$pars, 3)[1, ]) != 0)

  set.seed(1)
  res1 <- monty_sample(m, monty_sampler_hmc(0.5, 10), 200,
                       initial = c(0, 0))
  set.seed(1)
  res2 <- monty_sample(m, monty_sampler_hmc(0.5, 10, vcv = vcv), 2000,
                       initial = c(0, 0))
  expect_equal(acceptance(res1), 0)
  expect_gt(acceptance(res2), 0.9)
  pars <- t(array_drop(res2$pars, 3))
  expect_equal(cov(pars), vcv, tolerance = 0.2, ignore_attr = TRUE)
})


test_that("hmc with vcv gives the same results serially and simultaneously", {
  m <- monty_example("banana")
  sampler <- monty_sampler_hmc(epsilon = 0.3, n_integration_steps = 5,
                               vcv = matrix(c(1, 0.3, 0.3, 2), 2, 2))
  runner <- monty_runner_simultaneous()
  set.seed(1)
  res1 <- monty_sample(m, sampler, 100, n_chains = 3)
  set.seed(1)
  res2 <- monty_sample(m, sampler, 100, n_chains = 3, runner = runner)
  expect_equal(res2, res1)
})


test_that("hmc with vcv works with a single parameter", {
  m <- monty_dsl({
    a ~ Normal(0, 2)
  })
  sampler <- monty_sampler_hmc(epsilon = 0.8, n_integration_steps = 5,
                               vcv = matrix(4))
  runner <- monty_runner_simultaneous()
  set.seed(1)
  res1 <- monty_sample(m, sampler, 3000, n_chains = 2)
  set.seed(1)
  res2 <- monty_sample(m, sampler, 3000, n_chains = 2, runner = runner)
  expect_equal(res2, res1)
  expect_equal(var(as.vector(res1$pars)), 4, tolerance = 0.1)
})


test_that("can continue hmc with vcv", {
  m <- monty_example("banana")
  sampler <- monty_sampler_hmc(epsilon = 0.3, n_integration_steps = 5,
                               vcv = matrix(c(1, 0.3, 0.3, 2), 2, 2))
  set.seed(1)
  res1 <- monty_sample(m, sampler, 30, n_chains = 2, restartable = TRUE)
  set.seed(1)
  res2a <- monty_sample(m, sampler, 10, n_chains = 2, restartable = TRUE)
  res2b <- monty_sample_continue(res2a, 20, restartable = TRUE)
  expect_equal(res2b, res1)
})


test_that("can use vcv with parallel tempering over hmc", {
  posterior <- ex_mixture(5) + monty_dsl({
    x ~ Normal(0, 10)
  })
  sampler <- monty_sampler_parallel_tempering(
    n_rungs = 4,
    sampler = monty_sampler_hmc(epsilon = 0.3, n_integration_steps = 5,
                                vcv = matrix(2)))
  set.seed(1)
  res <- monty_sample(posterior, sampler, 2000)
  x <- as.vector(res$pars)
  ## Both modes (at -5 and 5) are visited roughly equally
  expect_equal(mean(x > 0), 0.5, tolerance = 0.2)
})
