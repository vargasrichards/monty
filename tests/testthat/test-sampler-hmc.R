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


test_that("default momentum gives each parameter set its own draw", {
  ## Parallel tempering passes several parameter sets (one per rung,
  ## as columns) with a single rng stream.  Each set must get an
  ## independent momentum: previously all sets shared one draw.
  m <- monty_dsl({
    a ~ Normal(0, 1)
    b ~ Normal(0, 1)
  })
  pars <- matrix(0, 2, 3)
  sample_momentum <- hmc_momentum(list(vcv = NULL), m, pars)

  rng1 <- monty_rng_create(seed = 1)
  rng2 <- monty_rng_create(seed = 1)
  p <- sample_momentum(rng1)
  expect_equal(dim(p), c(2, 3))
  expect_equal(p, matrix(monty_random_n_normal(6, 0, 1, rng2), 2, 3))
  expect_false(any(duplicated(t(p))))

  ## With one stream per parameter set (the simultaneous runner), each
  ## set's momentum comes from its own stream, as before.
  rng1 <- monty_rng_create(seed = 1, n_streams = 3)
  rng2 <- monty_rng_create(seed = 1, n_streams = 3)
  expect_equal(sample_momentum(rng1), monty_random_n_normal(2, 0, 1, rng2))

  ## A single parameter set is unchanged
  sample_momentum <- hmc_momentum(list(vcv = NULL), m, c(0, 0))
  rng1 <- monty_rng_create(seed = 1)
  rng2 <- monty_rng_create(seed = 1)
  expect_equal(sample_momentum(rng1), monty_random_n_normal(2, 0, 1, rng2))
})


test_that("default momentum keeps one row per parameter with one parameter", {
  m <- monty_dsl({
    a ~ Normal(0, 1)
  })
  sample_momentum <- hmc_momentum(list(vcv = NULL), m, matrix(0, 1, 4))
  p <- sample_momentum(monty_rng_create(seed = 1))
  expect_equal(dim(p), c(1, 4))
  expect_false(any(duplicated(as.vector(p))))
})


test_that("default momentum requires a compatible number of rng streams", {
  m <- monty_dsl({
    a ~ Normal(0, 1)
  })
  sample_momentum <- hmc_momentum(list(vcv = NULL), m, matrix(0, 1, 3))
  expect_error(
    sample_momentum(monty_rng_create(seed = 1, n_streams = 2)),
    "Expected a random number generator with 1 or 3 streams, not 2")
})


test_that("hmc step on several parameter sets keeps them independent", {
  ## Start four parameter sets from independent exact draws from the
  ## target, N(1.8, 0.9), and take one HMC step for all of them using
  ## a single rng stream, as parallel tempering does.  A valid kernel
  ## leaves the sets independent.  The trajectory length here is
  ## about a quarter of a period of the leapfrog dynamics, so the end
  ## point depends almost entirely on the momentum; when the sets
  ## shared one momentum they ended at nearly the same point
  ## (correlation 0.98 between sets).
  m <- monty_dsl({
    x ~ Normal(1.8, 0.9486833)
  })
  sampler <- monty_sampler_hmc(epsilon = 0.5, n_integration_steps = 3)
  rng <- monty_rng_create(seed = 1)
  r <- monty_rng_create(seed = 2)
  n_sets <- 4
  res <- t(replicate(1000, {
    pars <- matrix(monty_random_n_normal(n_sets, 1.8, sqrt(0.9), r), 1)
    chain <- list(pars = pars, density = m$density(pars))
    state <- sampler$initialise(chain, sampler$control, m, rng)
    drop(sampler$step(chain, state, sampler$control, m, rng)$pars)
  }))
  corr <- cor(res)[upper.tri(diag(n_sets))]
  expect_lt(max(abs(corr)), 0.15)
  ## and each set still has the right marginal distribution
  expect_equal(colMeans(res), rep(1.8, n_sets), tolerance = 0.05)
  expect_equal(apply(res, 2, var), rep(0.9, n_sets), tolerance = 0.15)
})


test_that("parallel tempering hmc gives the same results with identity vcv", {
  ## The default momentum and an identity 'vcv' now handle parameter
  ## sets in the same way.
  mu <- c(1, 2)
  s2 <- c(1, 4)
  likelihood <- monty_model(
    list(parameters = c("a", "b"),
         density = function(x) -0.5 * colSums((matrix(x, 2) - mu)^2 / s2),
         gradient = function(x) -(x - mu) / s2),
    monty_model_properties(allow_multiple_parameters = TRUE))
  posterior <- likelihood + monty_dsl({
    a ~ Normal(0, 10)
    b ~ Normal(0, 10)
  })
  sampler <- function(vcv) {
    monty_sampler_parallel_tempering(
      n_rungs = 4,
      sampler = monty_sampler_hmc(epsilon = 0.2, n_integration_steps = 5,
                                  vcv = vcv))
  }
  set.seed(1)
  res1 <- monty_sample(posterior, sampler(NULL), 50, n_chains = 2)
  set.seed(1)
  res2 <- monty_sample(posterior, sampler(diag(2)), 50, n_chains = 2)
  expect_identical(res1$pars, res2$pars)
})


test_that("parallel tempering with hmc samples the correct posterior", {
  ## Posterior is N(1.8, 0.9): likelihood N(2 | x, 1), prior N(0, 3^2).
  ## With shared momentum across rungs, this chain had a posterior
  ## variance of about 0.94-0.98 (0.976 +/- 0.007 over six long
  ## runs); it is now 0.906 +/- 0.005.  The test "hmc step on several
  ## parameter sets keeps them independent" checks the cause directly.
  likelihood <- monty_model(
    list(parameters = "x",
         density = function(x) dnorm(2, x, 1, log = TRUE),
         gradient = function(x) 2 - x),
    monty_model_properties(allow_multiple_parameters = TRUE))
  posterior <- likelihood + monty_dsl({
    x ~ Normal(0, 3)
  })
  sampler <- monty_sampler_parallel_tempering(
    n_rungs = 10,
    sampler = monty_sampler_hmc(epsilon = 0.5, n_integration_steps = 3))
  set.seed(1)
  res <- monty_sample(posterior, sampler, 5000)
  x <- as.vector(res$pars)
  expect_lt(abs(mean(x) - 1.8), 0.05)
  expect_lt(abs(var(x) - 0.9), 0.025)
})
