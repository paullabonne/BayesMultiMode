test_that("zero-inflated samplers recover structural mass and count means", {
  for (distribution in c("poisson", "neg_binomial", "shifted_poisson", "shifted_neg_binomial")) {
    set.seed(616)
    poisson = endsWith(distribution, "poisson")
    shift = if (startsWith(distribution, "shifted_")) 4 else 0
    counts = if (poisson) rpois(600, 8) else rnbinom(600, size = 5, mu = 8)
    observations = c(rep(0, 250), shift + counts)
    fit = bayes_fit(observations, 1, distribution, nb_iter = 500, burnin = 250,
                    print = FALSE, zero_inflated = TRUE)
    expect_lt(abs(mean(fit$mcmc[, "eta1"]) - 250 / 850), 0.06)
    count_mean = fit$mcmc[, if (poisson) "lambda2" else "mu2"]
    if (shift > 0) count_mean = count_mean + fit$mcmc[, "kappa2"]
    expect_lt(abs(mean(count_mean) - (shift + 8)), 1)
  }
})

test_that("zero-inflated count fits retain an exact atom and full likelihood", {
  observations = c(rep(0, 40), rep(c(2, 5, 9), 10))
  for (distribution in c("poisson", "neg_binomial", "shifted_poisson", "shifted_neg_binomial")) {
    set.seed(611)
    fit = bayes_fit(observations, 2, distribution, nb_iter = 80, burnin = 40,
                    print = FALSE, zero_inflated = TRUE)
    expect_s3_class(fit, "bayes_mixture")
    expect_true(fit$zero_inflated)
    expect_equal(fit$count_K, 2)
    expect_equal(fit$K, 3)
    expect_identical(fit$data, observations)
    expect_equal(nrow(fit$mcmc), 40)
    expect_true(all(is.finite(fit$mcmc_all)))
    expect_equal(unname(rowSums(fit$mcmc[, paste0("eta", 1:3)])), rep(1, 40))
    atom = fit$mcmc[1, paste0(fit$pars_names, 1)]
    names(atom) = fit$pars_names
    expect_equal(fit$pdf_func(0:3, atom), c(1, 0, 0, 0))
    for (iteration in c(1, 40, 80)) {
      probabilities = vapply(1:3, function(component) {
        parameters = fit$mcmc_all[iteration, paste0(fit$pars_names, component)]
        names(parameters) = fit$pars_names
        parameters[["eta"]] * fit$pdf_func(observations, parameters)
      }, numeric(length(observations)))
      expect_equal(fit$loglik[iteration], sum(log(rowSums(probabilities))))
    }
  }
  for (invalid in list(NA, 1, c(TRUE, FALSE), NULL)) {
    expect_error(bayes_fit(observations, 2, "poisson", zero_inflated = invalid),
                 "zero_inflated")
  }
  for (distribution in c("normal", "skew_normal")) {
    expect_error(bayes_fit(observations, 2, distribution, zero_inflated = TRUE),
                 "supported only")
  }
  for (distribution in c("neg_binomial", "shifted_neg_binomial")) {
    expect_error(bayes_fit(rep(0, 10), 2, distribution, zero_inflated = TRUE),
                 "positive full-data maximum")
  }
})

test_that("shifted samplers allocate zeros only to the atom and zero-shift counts", {
  observations = c(0, 1, 1, 3, 3)
  for (distribution in c("shifted_poisson", "shifted_neg_binomial")) {
    poisson = distribution == "shifted_poisson"
    sampler = if (poisson) gibbs_SFM_shifted_poisson else gibbs_SFM_shifted_neg_binomial
    sampler_env = new.env(parent = environment(sampler))
    environment(sampler) = sampler_env
    sampler_env$draw_kap_lambda = function(observations, kappa, lambda, ...) {
      list(kappa = if (min(observations) == 1) 0 else 2, lambda = lambda)
    }
    sampler_env$draw_kap_mu = function(observations, kappa, mu, ...) {
      list(kappa = if (min(observations) == 1) 0 else 2, mu = mu)
    }
    allocated = NULL
    sampler_env$draw_allocations = function(probabilities) {
      allocated <<- probabilities
      draw_allocations(probabilities)
    }
    arguments = list(y = observations, K = 2, nb_iter = 1,
                     priors = check_priors(list(), distribution, observations, TRUE),
                     print = FALSE, zero_inflated = TRUE)
    if (!poisson) arguments$nb_burnin = 0
    set.seed(617)
    draw = do.call(sampler, arguments)[1, ]

    shifts = unname(draw[c("kappa2", "kappa3")])
    expect_equal(sort(shifts), c(0, 2))
    expect_gt(allocated[1, 1], 0)
    expect_gt(allocated[1, 1 + which(shifts == 0)], 0)
    expect_equal(unname(allocated[1, 1 + which(shifts == 2)]), 0)
    expect_true(all(allocated[observations > 0, 1] == 0))

    count_mass = vapply(2:3, function(component) {
      residual = observations - draw[[paste0("kappa", component)]]
      density = if (poisson) {
        dpois(residual, lambda = draw[[paste0("lambda", component)]])
      } else {
        size = 1 / draw[[paste0("rtilde", component)]] - 1
        dnbinom(residual, size = size, mu = draw[[paste0("mu", component)]])
      }
      draw[[paste0("eta", component)]] * density
    }, numeric(length(observations)))
    mass = cbind(draw[["eta1"]] * (observations == 0), count_mass)
    expect_equal(unname(allocated), unname(mass / rowSums(mass)))
    expect_equal(draw[["loglik"]], sum(log(rowSums(mass))))
  }
})

test_that("zero-inflated Poisson draws retain an exact atom and full likelihood", {
  observations = c(rep(0, 40), rep(c(2, 5, 9), 10))
  priors = check_priors(list(), "poisson", observations, zero_inflated = TRUE)
  expect_equal(priors$L0, 1.1 / 5)
  set.seed(612)
  draws = gibbs_SFM(observations, 2, 80, 40, priors, FALSE, "poisson", TRUE)
  expect_identical(colnames(draws), c(paste0("eta", 1:3), paste0("lambda", 1:3), "loglik"))
  expect_true(all(is.finite(draws)))
  expect_true(all(draws[, "lambda1"] == 0))
  expect_true(all(draws[, "eta1"] > 0 & draws[, "eta1"] < 1))
  expect_equal(unname(rowSums(draws[, paste0("eta", 1:3)])), rep(1, 80))
  for (iteration in c(1, 40, 80)) {
    probabilities = vapply(1:3, function(component) {
      draws[iteration, paste0("eta", component)] *
        dpois(observations, draws[iteration, paste0("lambda", component)])
    }, numeric(length(observations)))
    expect_equal(unname(draws[iteration, "loglik"]), sum(log(rowSums(probabilities))))
  }
})

test_that("structural zeros have a separate Beta update from sparse count weights", {
  sampler = gibbs_SFM_poisson
  sampler_env = new.env(parent = environment(sampler))
  environment(sampler) = sampler_env
  count_history = list()
  allocation_history = list()
  sampler_env$draw_e0 = function(e0, nu0, S0, counts) {
    count_history[[length(count_history) + 1]] <<- counts
    list(e0, 0)
  }
  sampler_env$rdirichlet = function(n, alpha) matrix(c(1, 0), nrow = n)
  sampler_env$draw_allocations = function(probabilities) {
    allocation_history[[length(allocation_history) + 1]] <<- probabilities
    result = matrix(0L, 6, 3)
    result[1:3, 1] = 1L
    result[4:6, 2] = 1L
    result
  }
  priors = check_priors(list(zero_a = 2, zero_b = 4), "poisson", c(0, 2), TRUE)
  set.seed(613)
  draws = sampler(c(0, 0, 0, 2, 2, 2), 2, 2000, priors, FALSE, TRUE)
  expect_true(all(vapply(count_history, function(counts) identical(counts, c(3, 0)), logical(1))))
  expect_true(all(vapply(allocation_history, function(probabilities) {
    all(probabilities[4:6, 1] == 0) && probabilities[1, 2] > 0
  }, logical(1))))
  expect_equal(mean(draws[, "eta1"]), 5 / 12, tolerance = 0.02)
})

test_that("zero-inflated initialization handles sparse and all-zero data", {
  for (distribution in c("poisson", "neg_binomial", "shifted_poisson", "shifted_neg_binomial")) {
    for (observations in list(rep(0, 10), c(rep(0, 9), 3), rep(2, 10))) {
      if (endsWith(distribution, "neg_binomial") && all(observations == 0)) next
      priors = check_priors(list(), distribution, observations, TRUE)
      set.seed(614)
      draws = gibbs_SFM(observations, 3, 30, 15, priors, FALSE, distribution, TRUE)
      expect_true(all(is.finite(draws)))
      parameters = 2 + endsWith(distribution, "neg_binomial") + startsWith(distribution, "shifted_")
      expect_equal(ncol(draws), 4 * parameters + 1)
    }
  }
  for (invalid in list(0, -1, NA_real_, Inf, c(1, 2))) {
    expect_error(check_priors(list(zero_a = invalid), "poisson", c(0, 2), TRUE))
    expect_error(check_priors(list(zero_b = invalid), "poisson", c(0, 2), TRUE))
  }
})

test_that("vectorized allocations respect zero probabilities and CDF boundaries", {
  draw = draw_allocations
  draw_env = new.env(parent = environment(draw))
  environment(draw) = draw_env
  uniforms = c(0, 0.249, 0.25, 0.999, 1)
  draw_env$runif = function(n) {
    expect_equal(n, length(uniforms))
    uniforms
  }
  probabilities = matrix(rep(c(0, 0.25, 0, 0.75, 0), 5), ncol = 5, byrow = TRUE)
  allocations = draw(probabilities)
  expect_equal(max.col(allocations), c(2, 2, 4, 4, 4))
  expect_equal(rowSums(allocations), rep(1, 5))
  expect_true(all(allocations[, c(1, 3, 5)] == 0))
  expect_type(allocations, "integer")

  uniforms = (seq_len(1000) - 0.5) / 1000
  allocations = draw(matrix(rep(c(2, 3, 5, 0), 1000), ncol = 4, byrow = TRUE))
  expect_equal(colSums(allocations), c(200, 300, 500, 0))
  uniforms = c(0.15, 0.25, 0.95)
  probabilities = rbind(c(0.1, 0.9, 0), c(0, 0.2, 0.8), c(0.6, 0.4, 0))
  expect_equal(max.col(draw(probabilities)), c(2, 3, 2))
})

test_that("vectorized allocations handle singleton dimensions and reject invalid rows", {
  draw = draw_allocations
  draw_env = new.env(parent = environment(draw))
  environment(draw) = draw_env
  draw_env$runif = function(...) stop("Deterministic allocations need no random draw.")
  expect_identical(draw(matrix(1, 4, 1)), matrix(1L, 4, 1))
  expect_identical(draw(matrix(numeric(0), 0, 3)), matrix(integer(0), 0, 3))
  draw_env$runif = function(n) 0.9
  expect_identical(draw(matrix(c(1, 0), 1, 2)), matrix(c(1L, 0L), 1, 2))
  for (invalid in list(c(0.5, 0.5), matrix(numeric(0), 2, 0), matrix(c(NA, 1), 1),
                       matrix(c(Inf, 1), 1), matrix(c(-0.1, 1.1), 1),
                       matrix(c(0, 0), 1), matrix(c(1e308, 1e308), 1))) {
    expect_error(draw(invalid), "Allocation probabilities")
  }
})

test_that("deduplicated negative binomial PMFs preserve values and observation order", {
  observations = c(5, 0, 5, -1, 2, 0)
  for (log in c(FALSE, TRUE)) {
    expect_identical(dnbinom_unique(observations, size = 3, mu = 5, log = log),
                     dnbinom(observations, size = 3, mu = 5, log = log))
    expect_identical(dnbinom_unique(observations, 3, 0.4, log = log),
                     dnbinom(observations, 3, 0.4, log = log))
    expect_identical(dnbinom_unique(numeric(0), 3, 0.4, log = log), numeric(0))
  }
  expect_identical(dnbinom_unique(c(2, 2), size = c(1, 3), mu = c(2, 5)),
                   dnbinom(c(2, 2), size = c(1, 3), mu = c(2, 5)))
  evaluate = dnbinom_unique
  evaluate_env = new.env(parent = environment(evaluate))
  environment(evaluate) = evaluate_env
  evaluate_env$dnbinom = function(x, ...) {
    expect_identical(x, unique(observations))
    dnbinom(x, ...)
  }
  expect_identical(evaluate(observations, 3, 0.4), dnbinom(observations, 3, 0.4))
})

test_that("PMF deduplication preserves seeded negative binomial chains", {
  observations = rep(c(0, 1, 2, 4, 8, 15), c(8, 5, 12, 8, 5, 4))
  for (name in c("gibbs_SFM_neg_binomial", "gibbs_SFM_shifted_neg_binomial")) {
    sampler = get(name)
    reference_env = new.env(parent = environment(sampler))
    for (symbol in c(name, "rneg_binom", "draw_kap_mu")) {
      original = get(symbol, envir = environment(sampler))
      environment(original) = reference_env
      reference_env[[symbol]] = original
    }
    reference_env$dnbinom_unique = dnbinom
    set.seed(183)
    expected = reference_env[[name]](observations, 2, 80, 50,
                                     list(a0 = 1, A0 = 200, sig = 0.1), FALSE)
    set.seed(183)
    actual = sampler(observations, 2, 80, 50, list(a0 = 1, A0 = 200, sig = 0.1), FALSE)
    expect_identical(actual, expected)
  }
})

test_that("deduplicated Poisson PMFs preserve values and observation order", {
  observations = c(5, 0, 5, -1, 2, 0)
  for (log in c(FALSE, TRUE)) {
    expect_identical(dpois_unique(observations, 3, log = log), dpois(observations, 3, log = log))
    expect_identical(dpois_unique(numeric(0), 3, log = log), numeric(0))
    expect_identical(dpois_unique(observations, 0, log = log), dpois(observations, 0, log = log))
  }
  expect_identical(dpois_unique(c(2, 2), c(1, 3)), dpois(c(2, 2), c(1, 3)))
  evaluate = dpois_unique
  evaluate_env = new.env(parent = environment(evaluate))
  environment(evaluate) = evaluate_env
  evaluate_env$dpois = function(x, ...) {
    expect_identical(x, unique(observations))
    dpois(x, ...)
  }
  expect_identical(evaluate(observations, 3), dpois(observations, 3))
})

test_that("Poisson PMF deduplication preserves seeded chains and shift updates", {
  observations = rep(c(0, 1, 2, 4, 8, 15), c(8, 5, 12, 8, 5, 4))
  for (name in c("gibbs_SFM_poisson", "gibbs_SFM_shifted_poisson")) {
    sampler = get(name)
    reference_env = new.env(parent = environment(sampler))
    for (symbol in c(name, "draw_kap_lambda")) {
      original = get(symbol, envir = environment(sampler))
      environment(original) = reference_env
      reference_env[[symbol]] = original
    }
    reference_env$dpois_unique = dpois
    priors = list(a0 = 1, A0 = 200, l0 = 2, L0 = 1)
    set.seed(185)
    expected = reference_env[[name]](observations, 2, 80, priors, FALSE)
    set.seed(185)
    actual = sampler(observations, 2, 80, priors, FALSE)
    expect_identical(actual, expected)
  }
})

test_that("optimized normal and Poisson fits retain data, dimensions, and likelihoods", {
  for (distribution in c("normal", "skew_normal", "poisson", "shifted_poisson")) {
    set.seed(112)
    observations = switch(distribution,
      normal = c(rnorm(50, -3), rnorm(50, 3)),
      skew_normal = c(rnorm(50, -3), rnorm(50, 3)),
      poisson = c(rpois(50, 2), rpois(50, 12)),
      shifted_poisson = c(rpois(50, 2), 10 + rpois(50, 2)))
    fit = bayes_fit(observations, 2, distribution, nb_iter = 40, burnin = 10, print = FALSE)
    expected_columns = switch(distribution,
      normal = c("eta1", "eta2", "mu1", "mu2", "sigma1", "sigma2"),
      skew_normal = c("eta1", "eta2", "xi1", "xi2", "omega1", "omega2", "alpha1", "alpha2"),
      poisson = c("eta1", "eta2", "lambda1", "lambda2"),
      shifted_poisson = c("eta1", "eta2", "kappa1", "kappa2", "lambda1", "lambda2"))
    expect_identical(fit$data, observations)
    expect_identical(colnames(fit$mcmc), expected_columns)
    expect_equal(dim(fit$mcmc_all), c(40, length(expected_columns)))
    expect_equal(nrow(fit$mcmc), 30)
    expect_true(all(is.finite(fit$mcmc)))
    expect_equal(unname(rowSums(fit$mcmc[, c("eta1", "eta2")])), rep(1, 30))
    for (draw in c(2, 20, 40)) {
      probabilities = vapply(1:2, function(component) {
        parameters = fit$mcmc_all[draw, paste0(fit$pars_names, component)]
        names(parameters) = fit$pars_names
        parameters[["eta"]] * fit$pdf_func(observations, parameters)
      }, numeric(length(observations)))
      expect_equal(fit$loglik[draw], sum(log(rowSums(probabilities))), tolerance = 1e-8)
    }
  }
})

test_that("single-component samplers preserve allocation matrix dimensions", {
  for (distribution in c("normal", "skew_normal", "poisson", "shifted_poisson",
                          "neg_binomial", "shifted_neg_binomial")) {
    set.seed(12)
    observations = c(2, 3, 4, 5, 7, 10, 14)
    priors = check_priors(list(), distribution, observations)
    draws = gibbs_SFM(observations, 1, 20, 10, priors, FALSE, distribution)
    expect_equal(nrow(draws), 20)
    retained = if (distribution == "normal") draws[-1, , drop = FALSE] else draws
    expect_true(all(is.finite(retained)))
    expect_equal(unname(retained[, "eta1"]), rep(1, nrow(retained)))
  }
})

test_that("all samplers use vectorized allocations with zero-weight components", {
  samplers = list(normal = gibbs_SFM_normal, skew_normal = gibbs_SFM_skew_n,
                   poisson = gibbs_SFM_poisson, shifted_poisson = gibbs_SFM_shifted_poisson,
                   neg_binomial = gibbs_SFM_neg_binomial,
                   shifted_neg_binomial = gibbs_SFM_shifted_neg_binomial)
  for (distribution in names(samplers)) {
    sampler = samplers[[distribution]]
    sampler_env = new.env(parent = environment(sampler))
    environment(sampler) = sampler_env
    sampler_env$rmultinom = function(...) stop("Per-observation allocation must not be used.")
    sampler_env$rdirichlet = function(n, alpha) matrix(c(1, 0, 0), nrow = n)
    allocated_counts = numeric(0)
    sampler_env$draw_e0 = function(e0, nu0, S0, counts) {
      allocated_counts <<- c(allocated_counts, sum(counts))
      list(e0, 0)
    }
    set.seed(231)
    observations = rep(0:10, 3)
    arguments = list(y = observations, K = 3, nb_iter = 60, nb_burnin = 50,
             priors = check_priors(list(), distribution, observations), print = FALSE)
    arguments = arguments[names(arguments) %in% names(formals(sampler))]
    draws = do.call(sampler, arguments)
    retained = if (distribution == "normal") draws[-1, , drop = FALSE] else draws
    expect_equal(allocated_counts, rep(33, nrow(retained)))
    expect_true(all(is.finite(retained)))
    weights = retained[, paste0("eta", 1:3)]
    expect_equal(unname(rowSums(weights)), rep(1, nrow(retained)))
    expect_true(all(rowSums(weights > 0) == 1))
  }
})

test_that("collapsed concentration target integrates Dirichlet weights", {
  for (concentration in c(0.005, 0.2, 2)) {
    counts = c(2, 1)
    integral = integrate(function(weight) {
      weight^2 * (1 - weight) * dbeta(weight, concentration, concentration)
    }, 0, 1, rel.tol = 1e-9)$value
    expected = dgamma(concentration, 1, scale = 1/200, log = TRUE) + log(integral)
    expect_equal(post_e0(concentration, 1, 1/200, log = TRUE, counts = counts),
                 expected, tolerance = 1e-7)
  }
  expect_true(is.finite(post_e0(0.005, 1, 1/200, log = TRUE, counts = c(1000, 0, 0, 0, 0))))
  expect_equal(post_e0(0.005, 1, 1/200, log = TRUE, counts = rep(0, 5)),
               dgamma(0.005, 1, scale = 1/200, log = TRUE))
})

test_that("all samplers update collapsed concentration before refreshing weights", {
  samplers = list(normal = gibbs_SFM_normal, skew_normal = gibbs_SFM_skew_n,
                   poisson = gibbs_SFM_poisson, shifted_poisson = gibbs_SFM_shifted_poisson,
                   neg_binomial = gibbs_SFM_neg_binomial,
                   shifted_neg_binomial = gibbs_SFM_shifted_neg_binomial)
  for (distribution in names(samplers)) {
    sampler = samplers[[distribution]]
    sampler_env = new.env(parent = environment(sampler))
    environment(sampler) = sampler_env
    updates = character()
    sampler_env$draw_e0 = function(e0, nu0, S0, p = NULL, counts = NULL) {
      expect_null(p)
      expect_equal(sum(counts), 6)
      updates <<- c(updates, "concentration")
      list(0.2, 1)
    }
    sampler_env$rdirichlet = function(n, alpha) {
      updates <<- c(updates, "weights")
      expect_equal(sum(alpha), 6.4)
      matrix(alpha / sum(alpha), nrow = n)
    }
    arguments = list(y = 0:5, K = 2, nb_iter = 3, nb_burnin = 1,
             priors = check_priors(list(), distribution, 0:5), print = FALSE)
    arguments = arguments[names(arguments) %in% names(formals(sampler))]
    set.seed(17)
    draws = do.call(sampler, arguments)
    rows = if (distribution == "normal") 2:3 else 1:3
    expect_equal(attr(draws, "alpha")[rows], rep(0.2, length(rows)))
    expect_equal((attr(draws, "N")[rows, , drop = FALSE] + 0.2) / 6.4,
           draws[rows, c("eta1", "eta2"), drop = FALSE])
    expect_equal(updates, rep(c("concentration", "weights"), 3 - (distribution == "normal")))
  }
})

test_that("continuous samplers tolerate underflowed weights for empty components", {
  observations = rep(seq(-2, 2, length.out = 20), 2)
  for (distribution in c("normal", "skew_normal")) {
    sampler = if (distribution == "normal") gibbs_SFM_normal else gibbs_SFM_skew_n
    sampler_env = new.env(parent = environment(sampler))
    environment(sampler) = sampler_env
    sampler_env$rdirichlet = function(n, alpha) {
      matrix(c(1, rep(0, length(alpha) - 1)), nrow = n)
    }
    set.seed(123)
    draws = sampler(observations, K = 10, nb_iter = 20,
                    priors = check_priors(list(), distribution, observations), print = FALSE)
    retained = draws[-1, , drop = FALSE]
    expect_true(all(is.finite(retained)))
    expect_true(all(retained[, "eta1"] == 1))
    expect_true(all(retained[, paste0("eta", 2:10)] == 0))
  }
})

test_that("shifted Poisson shift likelihood includes every observation", {
  observations = c(3, 4, 6, 7)
  parameters = c(2, 5)
  expect_equal(post_kap(observations, parameters, "shifted_poisson"),
               sum(dpois(observations - 2, lambda = 5, log = TRUE)))
  expect_equal(post_kap(rep(1000, 20), c(0, 1000), "shifted_poisson"),
               sum(dpois(rep(1000, 20), lambda = 1000, log = TRUE)))
})

test_that("concentration updates use a finite log ratio", {
  update = draw_e0
  update_env = new.env(parent = environment(update))
  environment(update) = update_env
  step = log(0.3 / 0.2)
  update_env$rnorm = function(n, mean, sd) {
    expect_equal(c(mean, sd), c(0, 1))
    step
  }
  update_env$runif = function(...) 0
  weights = c(0.9, rep(0.1 / 999, 999))
  result = update(0.2, 2, 0.5, weights)
  expect_equal(result, list(0.3, 1))

  update_env$post_e0 = function(...) 0
  step = log(0.5)
  update_env$runif = function(...) 0.75
  expect_equal(update(0.2, 2, 0.5, weights), list(0.2, 0))
  update_env$runif = function(...) 0.25
  expect_equal(update(0.2, 2, 0.5, weights), list(0.1, 1))
})

test_that("shift updates reject candidates outside conditional support", {
  update = draw_kap
  update_env = new.env(parent = environment(update))
  environment(update) = update_env
  step = -1
  update_env$sample = function(...) step
  update_env$runif = function(...) 0
  observations = c(2, 4, 5)
  expect_equal(update(observations, c(0, 3), 0, 2, "shifted_poisson"), list(0, 0))
  step = 1
  expect_equal(update(observations, c(2, 3), 0, 2, "shifted_poisson"), list(2, 0))
  expect_equal(update(observations, c(0, 3), 0, 2, "shifted_poisson"), list(1, 1))
  expect_error(update(observations, c(3, 3), 0, 2, "shifted_poisson"),
               "outside its conditional support")
})

test_that("empty shifted Poisson components refresh shifts from their prior", {
  sampler = gibbs_SFM_shifted_poisson
  sampler_env = new.env(parent = environment(sampler))
  environment(sampler) = sampler_env
  sampler_env$kmeans = function(y, ...) {
    list(cluster = rep(1L, length(y)), centers = matrix(c(1, 3), ncol = 1))
  }
  sampler_env$rdirichlet = function(n, alpha) matrix(alpha / sum(alpha), nrow = n)
  sampler_env$draw_e0 = function(e0, ...) list(e0, 0)
  sampler_env$draw_kap_lambda = function(...) list(kappa = 0, lambda = 1)
  gamma_shapes = numeric(0)
  gamma_scales = numeric(0)
  sampler_env$rgamma = function(n, shape, scale) {
    gamma_shapes <<- c(gamma_shapes, shape)
    gamma_scales <<- c(gamma_scales, scale)
    2
  }
  prior_bound = NA_real_
  sampler_env$sample.int = function(n, size) {
    prior_bound <<- n
    n
  }
  result = sampler(0:5, 2, 1, list(a0 = 1, A0 = 200, l0 = 2, L0 = 1), FALSE)
  expect_equal(prior_bound, 6)
  expect_equal(unname(result[1, "kappa2"]), 5)
  expect_equal(gamma_shapes, c(17, 2))
  expect_equal(gamma_scales, c(1/7, 1))
  expect_true(all(is.finite(result)))
})

test_that("joint Poisson shift-rate draws preserve the mean and include the Gamma prior", {
  update = draw_kap_lambda
  update_env = new.env(parent = environment(update))
  environment(update) = update_env
  observations = c(4, 4, 6, 7)
  shifts = 0:4
  rates = 6 - shifts
  for (prior in list(c(2, 1.3), c(5, 0.2))) {
    probabilities = vapply(seq_along(shifts), function(candidate) {
      prod(dpois(observations - shifts[candidate], lambda = rates[candidate])) *
        dgamma(rates[candidate], shape = prior[1], rate = prior[2])
    }, numeric(1))
    update_env$sample.int = function(n, size, prob) {
      expect_equal(c(n, size), c(5, 1))
      expect_equal(prob / sum(prob), probabilities / sum(probabilities), tolerance = 1e-12)
      n
    }
    result = update(observations, kappa = 1, lambda = 5, l0 = prior[1], L0 = prior[2])
    expect_equal(result, list(kappa = 4, lambda = 2))
    expect_equal(result$kappa + result$lambda, 6)
  }
})

test_that("joint Poisson shift-rate draws respect support without truncating the rate prior", {
  update = draw_kap_lambda
  update_env = new.env(parent = environment(update))
  environment(update) = update_env
  update_env$sample.int = function(n, size, prob) {
    expect_equal(n, 4)
    n
  }
  expect_equal(update(c(4, 5), 2, 2, 2, 1), list(kappa = 3, lambda = 1))
  update_env$sample.int = function(n, size, prob) {
    expect_equal(n, 5)
    n
  }
  expect_equal(update(c(4, 5), 2, 12, 2, 1), list(kappa = 4, lambda = 10))
  update_env$sample.int = function(...) stop("A singleton support needs no random draw.")
  expect_equal(update(c(0, 1), 0, 2, 2, 1), list(kappa = 0, lambda = 2))
  expect_equal(update(c(4, 5), 0, 0.5, 2, 1), list(kappa = 0, lambda = 0.5))
  expect_error(update(c(0, 1), 0, 0, 2, 1), "conditional support")
})

test_that("joint Poisson shift-rate probabilities remain stable for small likelihoods", {
  update = draw_kap_lambda
  update_env = new.env(parent = environment(update))
  environment(update) = update_env
  observations = rep(c(4, 6, 7), 1000)
  expect_equal(exp(sum(dpois(observations - 1, lambda = 5, log = TRUE))), 0)
  update_env$sample.int = function(n, size, prob) {
    expect_true(all(is.finite(prob)))
    expect_equal(max(prob), 1)
    which.max(prob)
  }
  result = update(observations, 1, 5, 2, 1)
  expect_equal(result$kappa + result$lambda, 6)
  update_env$dpois_unique = function(observations, ...) rep(-Inf, length(observations))
  expect_error(update(observations, 1, 5, 2, 1), "Non-finite joint shift-rate")
})

test_that("shifted Poisson sampler follows joint moves with the conditional Gamma update", {
  sampler = gibbs_SFM_shifted_poisson
  sampler_env = new.env(parent = environment(sampler))
  environment(sampler) = sampler_env
  sampler_env$kmeans = function(y, ...) {
    list(cluster = rep(1L, length(y)), centers = matrix(6, ncol = 1))
  }
  sampler_env$draw_kap = function(...) stop("The shift-only update must not be used.")
  iteration = 0L
  sampler_env$draw_kap_lambda = function(observations, kappa, lambda, l0, L0) {
    iteration <<- iteration + 1L
    expect_equal(observations, c(5, 6, 8))
    expect_equal(c(l0, L0), c(2, 1))
    if (iteration == 1) {
      expect_equal(c(kappa, lambda), c(0, 1))
      list(kappa = 0, lambda = 1)
    } else {
      expect_equal(c(kappa, lambda), c(0, 6))
      list(kappa = 4, lambda = 2)
    }
  }
  sampler_env$rgamma = function(n, shape, scale) {
    expect_equal(c(n, shape, scale), c(1, if (iteration == 1) 21 else 9, 1/4))
    if (iteration == 1) 6 else 3
  }
  result = sampler(c(5, 6, 8), 1, 2, list(a0 = 1, A0 = 200, l0 = 2, L0 = 1), FALSE)
  expect_equal(unname(result[2, c("kappa1", "lambda1")]), c(4, 3))
  expect_equal(unname(result[2, "loglik"]), sum(dpois(c(1, 2, 4), lambda = 3, log = TRUE)))
})

test_that("joint shifted Poisson fits retain valid draws and log likelihoods", {
  set.seed(118)
  observations = c(15 + rpois(80, 5), 45 + rpois(80, 2))
  fit = bayes_fit(observations, K = 3, dist = "shifted_poisson",
                  nb_iter = 120, burnin = 75, print = FALSE)
  expect_equal(dim(fit$mcmc_all), c(120, 9))
  expect_equal(nrow(fit$mcmc), 45)
  expect_identical(colnames(fit$mcmc_all),
                   c("eta1", "eta2", "eta3", "kappa1", "kappa2", "kappa3",
                     "lambda1", "lambda2", "lambda3"))
  expect_true(all(is.finite(fit$mcmc_all)))
  weights = fit$mcmc_all[, paste0("eta", 1:3)]
  shifts = fit$mcmc_all[, paste0("kappa", 1:3)]
  rates = fit$mcmc_all[, paste0("lambda", 1:3)]
  expect_equal(unname(rowSums(weights)), rep(1, 120))
  expect_true(all(weights >= 0))
  expect_true(all(shifts >= 0 & shifts <= max(observations) & shifts %% 1 == 0))
  expect_true(all(rates > 0))
  for (draw in c(1, 50, 75, 120)) {
    probabilities = vapply(1:3, function(component) {
      weights[draw, component] * dpois(observations - shifts[draw, component], rates[draw, component])
    }, numeric(length(observations)))
    expect_true(all(rowSums(probabilities) > 0))
    expect_equal(fit$loglik[draw], sum(log(rowSums(probabilities))), tolerance = 1e-8)
  }
})

test_that("joint shift-mean draws preserve the mean and use the conditional likelihood", {
  update = draw_kap_mu
  update_env = new.env(parent = environment(update))
  environment(update) = update_env
  observations = c(4, 4, 6, 7)
  shifts = 0:4
  means = 6 - shifts
  log_probabilities = vapply(seq_along(shifts), function(candidate) {
    sum(dnbinom(observations - shifts[candidate], size = 3,
                mu = means[candidate], log = TRUE))
  }, numeric(1))
  update_env$sample.int = function(n, size, prob) {
    expect_equal(n, length(shifts))
    expect_equal(size, 1)
    expect_equal(prob / sum(prob), exp(log_probabilities - max(log_probabilities)) /
                   sum(exp(log_probabilities - max(log_probabilities))))
    n
  }
  result = update(observations, kappa = 1, mu = 5, r_tilde = 0.25, mu_max = 7)
  expect_equal(result, list(kappa = 4, mu = 2))
  expect_equal(result$kappa + result$mu, 6)
})

test_that("joint shift-mean draws respect both shift and mean support", {
  update = draw_kap_mu
  update_env = new.env(parent = environment(update))
  environment(update) = update_env
  update_env$sample.int = function(n, size, prob) {
    expect_equal(n, 3)
    1L
  }
  expect_equal(update(c(8, 9), 7, 9, 0.25, mu_max = 10), list(kappa = 6, mu = 10))

  update_env$sample.int = function(n, size, prob) {
    expect_equal(n, 4)
    n
  }
  expect_equal(update(c(4, 5), 2, 2, 0.25, mu_max = 5), list(kappa = 3, mu = 1))

  update_env$sample.int = function(...) stop("A singleton support needs no random draw.")
  expect_equal(update(c(5, 6), 5, 6, 0.25, mu_max = 6), list(kappa = 5, mu = 6))
  expect_equal(update(c(0, 1), 0, 2, 0.25, mu_max = 5), list(kappa = 0, mu = 2))
  expect_error(update(c(0, 1), 0, 10, 0.25, mu_max = 5), "conditional support")
})

test_that("joint shift-mean probabilities remain stable for small likelihoods", {
  update = draw_kap_mu
  update_env = new.env(parent = environment(update))
  environment(update) = update_env
  observations = rep(c(4, 6, 7), 1000)
  expect_equal(exp(sum(dnbinom(observations - 1, size = 3, mu = 5, log = TRUE))), 0)
  update_env$sample.int = function(n, size, prob) {
    expect_true(all(is.finite(prob)))
    expect_equal(max(prob), 1)
    which.max(prob)
  }
  result = update(observations, 1, 5, 0.25, mu_max = 7)
  expect_equal(result$kappa + result$mu, 6)
  update_env$dnbinom_unique = function(x, ...) rep(-Inf, length(x))
  expect_error(update(observations, 1, 5, 0.25, mu_max = 7), "Non-finite joint shift-mean")
})

test_that("shifted negative binomial sampler passes both joint draws to the next update", {
  sampler = gibbs_SFM_shifted_neg_binomial
  sampler_env = new.env(parent = environment(sampler))
  environment(sampler) = sampler_env
  sampler_env$kmeans = function(y, ...) {
    list(cluster = rep(1L, length(y)), centers = matrix(6, ncol = 1))
  }
  sampler_env$draw_kap = function(...) stop("The shift-only update must not be used.")
  sampler_env$draw_kap_mu = function(x, kappa, mu, r_tilde, mu_max) {
    expect_equal(x, c(5, 6, 8))
    expect_equal(c(kappa, mu, r_tilde, mu_max), c(0, 6, 0.4, 8))
    list(kappa = 4, mu = 2)
  }
  sampler_env$rneg_binom = function(Y, std, d_mu, d_rtilde, mu_max) {
    expect_equal(Y, c(1, 2, 4))
    expect_equal(d_mu, 2)
    expect_equal(mu_max, 8)
    c(d_mu, d_rtilde, 0, std)
  }
  result = sampler(c(5, 6, 8), 1, 1, 0, list(a0 = 1, A0 = 200, sig = 0.1), FALSE)
  expect_equal(unname(result[1, c("kappa1", "mu1")]), c(4, 2))
})

test_that("joint shifted negative binomial fits retain valid draws and log likelihoods", {
  set.seed(117)
  observations = c(5 + rnbinom(80, size = 3, mu = 10),
                    50 + rnbinom(80, size = 2, mu = 1))
  fit = bayes_fit(observations, K = 2, dist = "shifted_neg_binomial",
                  nb_iter = 120, burnin = 75, print = FALSE)
  expect_equal(dim(fit$mcmc_all), c(120, 8))
  expect_equal(nrow(fit$mcmc), 45)
  expect_identical(colnames(fit$mcmc_all),
                   c("eta1", "eta2", "kappa1", "kappa2", "mu1", "mu2", "rtilde1", "rtilde2"))
  expect_true(all(is.finite(fit$mcmc_all)))
  weights = fit$mcmc_all[, c("eta1", "eta2")]
  shifts = fit$mcmc_all[, c("kappa1", "kappa2")]
  means = fit$mcmc_all[, c("mu1", "mu2")]
  shapes = fit$mcmc_all[, c("rtilde1", "rtilde2")]
  expect_equal(unname(rowSums(weights)), rep(1, 120))
  expect_true(all(weights >= 0))
  expect_true(all(shifts >= 0 & shifts <= max(observations) & shifts %% 1 == 0))
  expect_true(all(means > 0 & means <= max(observations)))
  expect_true(all(shapes > 0 & shapes < 0.5))
  expect_true(all(shifts[, 1] <= shifts[, 2]))
  for (draw in c(1, 50, 51, 75, 120)) {
    probabilities = vapply(1:2, function(component) {
      weights[draw, component] * dnbinom(observations - shifts[draw, component],
        size = 1 / shapes[draw, component] - 1, mu = means[draw, component])
    }, numeric(length(observations)))
    expect_equal(fit$loglik[draw], sum(log(rowSums(probabilities))), tolerance = 1e-8)
  }
})

test_that("count samplers never replace invalid allocations with uniform draws", {
  for (sampler in list(gibbs_SFM_poisson, gibbs_SFM_shifted_poisson,
                       gibbs_SFM_neg_binomial, gibbs_SFM_shifted_neg_binomial)) {
    sampler_env = new.env(parent = environment(sampler))
    environment(sampler) = sampler_env
    sampler_env$rdirichlet = function(n, alpha) matrix(c(0.5, 0.5), nrow = n)
    sampler_env$draw_kap = function(...) list(0, 0)
    sampler_env$draw_kap_lambda = function(observations, kappa, lambda, ...) list(kappa = 0, lambda = lambda)
    sampler_env$draw_kap_mu = function(x, kappa, mu, ...) list(kappa = 0, mu = mu)
    sampler_env$rneg_binom = function(...) c(2, 0.2, 0, 0.1)
    zero_density = function(observations, ...) rep(0, length(observations))
    sampler_env$dpois = zero_density
    sampler_env$dpois_unique = zero_density
    sampler_env$dnbinom = zero_density
    sampler_env$dnbinom_unique = zero_density
    arguments = list(y = 0:5, K = 2, nb_iter = 2, nb_burnin = 1,
                     priors = list(a0 = 10, A0 = 50, l0 = 2, L0 = 1, sig = 0.1), print = FALSE)
    arguments = arguments[names(arguments) %in% names(formals(sampler))]
    expect_error(do.call(sampler, arguments), "Non-finite count allocation")
  }
})

test_that("samplers sum log mixture probabilities over observations", {
  samplers = list(gibbs_SFM_normal, gibbs_SFM_skew_n, gibbs_SFM_poisson,
                  gibbs_SFM_shifted_poisson, gibbs_SFM_neg_binomial,
                  gibbs_SFM_shifted_neg_binomial)
  observations = rep(0:5, 2)
  expected_loglik = sum(dpois(observations, lambda = 3, log = TRUE))
  priors = list(a0 = 1, A0 = 200, b0 = 2, B0 = 25, c0 = 2.5,
                g0 = 0.5, G0 = 1, C0 = 1, D_xi = 1, D_psi = 1,
                l0 = 1.1, L0 = 1, sig = 0.1)

  for (sampler in samplers) {
    set.seed(123)
    sampler_env = new.env(parent = environment(sampler))
    environment(sampler) = sampler_env
    sampler_env$rdirichlet = function(count, alpha) matrix(c(0.6, 0.4), nrow = 1)
    sampler_env$draw_e0 = function(e0, ...) list(e0, 0)
    sampler_env$draw_kap = function(...) list(0, 0)
    sampler_env$draw_kap_lambda = function(observations, kappa, lambda, ...) list(kappa = 0, lambda = lambda)
    sampler_env$draw_kap_mu = function(x, kappa, mu, ...) list(kappa = 0, mu = mu)
    sampler_env$rtnorm = function(count, ...) rep(0, count)
    sampler_env$rmvnorm = function(count, mean, ...) matrix(mean, nrow = count)
    fixed_density = function(observations, ...) dpois(observations, lambda = 3)
    sampler_env$dnorm = fixed_density
    sampler_env$dsn = fixed_density
    sampler_env$dpois = fixed_density
    sampler_env$dpois_unique = fixed_density
    sampler_env$dnbinom = fixed_density
    sampler_env$dnbinom_unique = fixed_density

    arguments = list(y = observations, K = 2, nb_iter = 3, nb_burnin = 0,
                     priors = priors, print = FALSE)
    arguments = arguments[names(arguments) %in% names(formals(sampler))]
    result = do.call(sampler, arguments)

    expect_equal(unname(result[2:3, "loglik"]), rep(expected_loglik, 2))
  }
})

test_that("negative binomial Gaussian proposals are rejected outside support", {
  update = rneg_binom
  update_env = new.env(parent = environment(update))
  environment(update) = update_env
  update_env$qgamma = function(...) 1 / 5
  update_env$runif = function(...) 1e-12
  proposal_count = 0L
  candidate = 0.2
  update_env$rnorm = function(...) {
    proposal_count <<- proposal_count + 1L
    candidate
  }

  observations = c(0, 1, 2, 3, 5, 8, 12)
  for (candidate in c(-0.1, 0, 0.5, 0.6)) {
    proposal_count = 0L
    result = update(observations, 0.1, 5, 0.2, mu_max = 12)
    expect_equal(result[2:4], c(0.2, 0, 0.1))
    expect_equal(proposal_count, 1L)
  }

  candidate = 0.005
  result = update(observations, 0.1, 5, 0.2, mu_max = 12)
  expect_equal(result[2:3], c(0.005, 1))
})

test_that("negative binomial Gaussian acceptance follows the likelihood ratio", {
  update = rneg_binom
  update_env = new.env(parent = environment(update))
  environment(update) = update_env
  update_env$qgamma = function(...) 1 / 5
  update_env$rnorm = function(...) 0.4

  observations = rep(5, 10)
  current_loglik = sum(dnbinom(observations, size = 4, mu = 5, log = TRUE))
  candidate_loglik = sum(dnbinom(observations, size = 1.5, mu = 5, log = TRUE))
  acceptance_probability = exp(candidate_loglik - current_loglik)
  expect_lt(acceptance_probability, 1)

  update_env$runif = function(...) acceptance_probability / 2
  result = update(observations, 0.1, 5, 0.2, mu_max = 5)
  expect_equal(result[2:3], c(0.4, 1))

  update_env$runif = function(...) (1 + acceptance_probability) / 2
  result = update(observations, 0.1, 5, 0.2, mu_max = 5)
  expect_equal(result[2:3], c(0.2, 0))
})

test_that("rtilde batch adaptation targets 30 to 40 percent and diminishes", {
  expect_equal(adapt_rtilde_proposals(rep(0.1, 6), c(0, 15, 17, 20, 50, 0),
                                     c(rep(50, 5), 0), 1),
               0.1 * exp(c(-0.1, 0, 0, 0, 0.1, 0)))
  expect_equal(adapt_rtilde_proposals(c(0.1, 0.1), c(0, 50), c(50, 50), 400),
               0.1 * exp(c(-0.05, 0.05)))
  expect_lt(adapt_rtilde_proposals(0.005, 0, 50, 1), 0.005)
})

test_that("negative binomial samplers adapt only at complete burn-in batches", {
  for (sampler in list(gibbs_SFM_neg_binomial, gibbs_SFM_shifted_neg_binomial)) {
    sampler_env = new.env(parent = environment(sampler))
    environment(sampler) = sampler_env
    sampler_env$draw_kap_mu = function(x, kappa, mu, ...) list(kappa = 0, mu = mu)
    sampler_env$draw_e0 = function(e0, ...) list(e0, 0)
    for (burnin in c(0, 49, 100, 125)) {
      scales = numeric(0)
      batches = list()
      sampler_env$rneg_binom = function(Y, std, d_mu, d_rtilde, mu_max) {
        scales <<- c(scales, std)
        iteration = length(scales)
        accepted = as.numeric(iteration <= 50 || iteration > 100)
        c(d_mu, d_rtilde, accepted, std)
      }
      sampler_env$adapt_rtilde_proposals = function(std, accepted, proposed, batch) {
        batches[[length(batches) + 1L]] <<- c(accepted, proposed, batch)
        adapt_rtilde_proposals(std, accepted, proposed, batch)
      }
      sampler(c(2, 3, 4), 1, 180, burnin, list(a0 = 1, A0 = 200, sig = 0.1), FALSE)
      expected = rep(0.1, 180)
      if (burnin >= 100) expected[51:100] = 0.1 * exp(0.1)
      expect_equal(scales, expected)
      expect_equal(batches, if (burnin >= 100) list(c(50, 50, 1), c(0, 50, 2)) else list())
    }
  }
})

test_that("rtilde batches exclude empty components and count only actual proposals", {
  for (sampler in list(gibbs_SFM_neg_binomial, gibbs_SFM_shifted_neg_binomial)) {
    sampler_env = new.env(parent = environment(sampler))
    environment(sampler) = sampler_env
    sampler_env$kmeans = function(y, ...) {
      list(cluster = rep(1L, length(y)), centers = matrix(c(2, 3, 4), ncol = 1))
    }
    iteration = 0L
    scales = numeric(0)
    batches = list()
    sampler_env$rdirichlet = function(n, alpha) {
      iteration <<- iteration + 1L
      matrix(if (iteration < 10) c(1, 0, 0) else c(0, 1, 0), nrow = n)
    }
    sampler_env$draw_e0 = function(e0, ...) list(e0, 0)
    sampler_env$draw_kap_mu = function(x, kappa, mu, ...) list(kappa = 0, mu = mu)
    sampler_env$sample.int = function(...) 1L
    sampler_env$rneg_binom = function(Y, std, d_mu, d_rtilde, mu_max) {
      scales <<- c(scales, std)
      c(d_mu, d_rtilde, as.numeric(length(Y) > 0 && d_mu == 2), std)
    }
    sampler_env$adapt_rtilde_proposals = function(std, accepted, proposed, batch) {
      batches[[length(batches) + 1L]] <<- list(accepted = accepted, proposed = proposed)
      adapt_rtilde_proposals(std, accepted, proposed, batch)
    }
    sampler(0:5, 3, 60, 50, list(a0 = 1, A0 = 200, sig = 0.1), FALSE)
    expect_equal(batches, list(list(accepted = c(10, 0, 0), proposed = c(10, 40, 0))))
    scales = matrix(scales, ncol = 3, byrow = TRUE)
    expect_equal(scales[1:50, ], matrix(0.1, nrow = 50, ncol = 3))
    expect_equal(scales[51:60, ], matrix(0.1 * exp(c(0.1, -0.1, 0)),
                                        nrow = 10, ncol = 3, byrow = TRUE))
  }
})

test_that("shifted negative binomial sorting preserves proposal scales and batch histories", {
  sampler = gibbs_SFM_shifted_neg_binomial
  sampler_env = new.env(parent = environment(sampler))
  environment(sampler) = sampler_env
  sampler_env$kmeans = function(y, ...) {
    list(cluster = c(1L, 1L, 2L, 2L), centers = matrix(c(2, 4), ncol = 1))
  }
  sampler_env$rdirichlet = function(n, alpha) matrix(c(0.5, 0.5), nrow = n)
  sampler_env$draw_e0 = function(e0, ...) list(e0, 0)
  sampler_env$draw_allocations = function(probabilities) {
    expect_equal(dim(probabilities), c(4, 2))
    cbind(c(1, 1, 0, 0), c(0, 0, 1, 1))
  }
  shift_calls = 0L
  records = list()
  sampler_env$draw_kap_mu = function(x, kappa, mu, ...) {
    shift_calls <<- shift_calls + 1L
    iteration = ceiling(shift_calls / 2)
    reversed = iteration >= 25 && iteration < 75
    shift = if (mu == 2) as.numeric(reversed) else as.numeric(!reversed)
    list(kappa = shift, mu = mu)
  }
  sampler_env$rneg_binom = function(Y, std, d_mu, d_rtilde, mu_max) {
    records[[length(records) + 1L]] <<- c(iteration = ceiling(shift_calls / 2),
                                        identity = d_mu, scale = std)
    c(d_mu, d_rtilde, as.numeric(d_mu == 2), std)
  }
  sampler(c(10, 11, 20, 21), 2, 160, 100, list(a0 = 1, A0 = 200, sig = 0.1), FALSE)
  records = do.call(rbind, records)
  direction = ifelse(records[, "identity"] == 2, 1, -1)
  adjustments = as.numeric(records[, "iteration"] > 50) + as.numeric(records[, "iteration"] > 100)
  expect_equal(unname(records[, "scale"]), 0.1 * exp(direction * adjustments * 0.1))
})

test_that("negative binomial mean draws use the fixed full-data bound", {
  update = rneg_binom
  update_env = new.env(parent = environment(update))
  environment(update) = update_env
  update_env$rgamma = function(n, ...) rep(1, n)
  update_env$rnorm = function(...) -1
  update_env$runif = function(...) 0.5

  zeros = update(c(0, 0), 0.1, 2, 0.2, mu_max = 10)
  small_counts = update(c(0, 1), 0.1, 2, 0.2, mu_max = 10)
  log_probability = pgamma(1 / 10, shape = 7, scale = 1 / 8,
                           lower.tail = FALSE, log.p = TRUE) + log(0.5)
  expected_mean = 1 / qgamma(log_probability, shape = 7, scale = 1 / 8,
                             lower.tail = FALSE, log.p = TRUE)
  expect_equal(zeros[1], expected_mean)
  expect_equal(small_counts[1], expected_mean)
  expect_gt(expected_mean, 1)
  expect_lt(expected_mean, 10)

  update_env$rgamma = function(n, ...) rep(1e5, n)
  result = update(c(0, 0), 0.1, 2, 0.2, mu_max = 10)
  expect_gt(result[1], 0)
  expect_lte(result[1], 10)
})

test_that("empty negative binomial components draw directly from their priors", {
  update = rneg_binom
  update_env = new.env(parent = environment(update))
  environment(update) = update_env
  uniform_bounds = list()
  update_env$runif = function(n, min, max) {
    uniform_bounds[[length(uniform_bounds) + 1]] <<- c(min, max)
    (min + max) / 2
  }
  update_env$rgamma = function(...) stop("An empty component has no latent observations.")
  update_env$rnorm = function(...) stop("An empty component needs no MH proposal.")

  result = update(numeric(0), 0.1, 2, 0.2, mu_max = 10)
  expect_equal(result, c(5, 0.25, 0, 0.1))
  expect_equal(uniform_bounds, list(c(0, 10), c(0, 0.5)))
})

test_that("both negative binomial samplers pass fixed bounds and empty allocations", {
  for (sampler in list(gibbs_SFM_neg_binomial, gibbs_SFM_shifted_neg_binomial)) {
    sampler_env = new.env(parent = environment(sampler))
    environment(sampler) = sampler_env
    sampler_env$kmeans = function(y, ...) {
      list(cluster = rep(1L, length(y)), centers = matrix(c(0, 2), ncol = 1))
    }
    sampler_env$rdirichlet = function(n, alpha) matrix(alpha / sum(alpha), nrow = n)
    sampler_env$draw_e0 = function(e0, ...) list(e0, 0)
    sampler_env$draw_kap = function(...) list(0, 0)
    sampler_env$sample.int = function(n, size) n
    component_counts = numeric(0)
    prior_bounds = numeric(0)
    initial_means = numeric(0)
    sampler_env$rneg_binom = function(Y, std, d_mu, d_rtilde, mu_max) {
      component_counts <<- c(component_counts, length(Y))
      prior_bounds <<- c(prior_bounds, mu_max)
      initial_means <<- c(initial_means, d_mu)
      rneg_binom(Y, std, d_mu, d_rtilde, mu_max = mu_max)
    }

    result = sampler(c(0, 1, 2, 3, 4, 5), K = 2, nb_iter = 1, nb_burnin = 0,
                     priors = list(a0 = 1, A0 = 200, sig = 0.1), print = FALSE)
    expect_equal(component_counts, c(6, 0))
    expect_equal(prior_bounds, c(5, 5))
    expect_equal(initial_means, c(2.5, 2))
    expect_true(all(is.finite(result)))
    if ("kappa2" %in% colnames(result)) {
      expect_equal(unname(result[1, "kappa2"]), 5)
    }
  }
})