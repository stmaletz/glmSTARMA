test_that("the public accessors return components of GLM simulations", {
    withr::local_seed(42)
    model <- list(intercept = "homogeneous")
    sim <- glmstarma.sim(5L, list(intercept = 1), model,
                         family = vpoisson(), wlist = list(diag(2)), n_start = 1L)

    expect_identical(glmSTARMA::get_observations(sim), sim$observations)
    expect_identical(glmSTARMA::get_link_values(sim), sim$link_values)
    expect_identical(glmSTARMA::get_parameters(sim), sim$parameters)
    expect_identical(glmSTARMA::get_model_orders(sim), sim$model)
    expect_identical(glmSTARMA::get_family(sim), sim$family)
    expect_equal(glmSTARMA::get_dispersion_values(sim), matrix(1, 2, 5))
})

test_that("the public accessors support both components of DGLM simulations", {
    withr::local_seed(42)
    model <- list(intercept = "homogeneous")
    sim <- dglmstarma.sim(5L, list(intercept = 1), list(intercept = 0.1),
                          model, model, family = vquasipoisson(),
                          wlist = list(diag(2)), n_start = 1L)

    expect_identical(glmSTARMA::get_observations(sim), sim$observations)
    expect_identical(glmSTARMA::get_link_values(sim), sim$link_values)
    expect_identical(glmSTARMA::get_pseudo_observations(sim), sim$pseudo_observations)
    expect_identical(glmSTARMA::get_dispersion_values(sim), sim$dispersion_values)
    expect_identical(glmSTARMA::get_parameters(sim), sim$parameters_mean)
    expect_identical(glmSTARMA::get_parameters(sim, type = "dispersion"), sim$parameters_dispersion)
    expect_identical(glmSTARMA::get_model_orders(sim), sim$mean_model)
    expect_identical(glmSTARMA::get_model_orders(sim, type = "dispersion"), sim$dispersion_model)
    expect_identical(glmSTARMA::get_family(sim), sim$mean_family)
    expect_identical(glmSTARMA::get_family(sim, type = "dispersion"), sim$dispersion_family)
})
