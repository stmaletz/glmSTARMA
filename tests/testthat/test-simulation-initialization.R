test_that("simulation control accepts a parameter method or finite numeric matrix", {
    initial <- matrix(1:4, 2, 2)
    expect_identical(glmstarma_sim.control(init_link = initial)$init_link, initial)
    expect_identical(glmstarma_sim.control()$init_link, "parameter")
    for (value in list(NULL, NA_character_, "other", c("parameter", "parameter"),
                       1, matrix("parameter"), matrix(TRUE), matrix(NA_real_), matrix(Inf))) {
        expect_error(glmstarma_sim.control(init_link = value), "init_link")
    }
})

test_that("GLM simulation uses the supplied initial link matrix and keeps the default", {
    model <- list(intercept = "homogeneous", past_obs = 0,
                  past_obs_time_lags = 2, past_mean = 0)
    parameters <- list(intercept = 1, past_obs = 0.2, past_mean = 0.1)
    initial <- matrix(1:4, 2, 2)
    simulate <- function(...) {
        withr::local_seed(42)
        glmstarma.sim(3, parameters, model, family = vpoisson("identity"),
                      wlist = list(diag(2)), n_start = 2, control = list(...))
    }

    expect_error(simulate(init_link = matrix(1, 1, 2)), "init_link.*2 rows and 2 columns")
    expect_error(simulate(init_link = matrix(1, 2, 3)), "init_link.*2 rows and 2 columns")
    sim <- simulate(init_link = initial, return_burn_in = TRUE)
    expect_equal(sim$link_values[, 1:2], initial)
    expect_equal(sim$link_values[, 3], 1 + 0.2 * sim$observations[, 1] + 0.1 * initial[, 2])
    expect_equal(simulate(init_link = initial)$observations, sim$observations[, 3:5])

    expected_default <- matrix(1 / (1 - (0.1 + 0.2)), 2, 2)
    default <- simulate(return_burn_in = TRUE)
    expect_equal(default$link_values[, 1:2], expected_default)
    explicit <- simulate(init_link = expected_default, return_burn_in = TRUE)
    expect_identical(default$observations, explicit$observations)
    expect_identical(default$link_values, explicit$link_values)
})

test_that("DGLM simulation uses the maximum lag from either model for initial links", {
    model_mean <- list(intercept = "homogeneous", past_obs = 0, past_mean = 0)
    model_dispersion <- list(intercept = "homogeneous", past_obs = 0, past_obs_time_lags = 2)
    initial <- matrix(c(0.2, 0.4, 0.5, 0.7), 2, 2)
    simulate <- function(init_link) {
        withr::local_seed(42)
        dglmstarma.sim(3, list(intercept = 1, past_obs = 0, past_mean = 0.2),
                       list(intercept = 0, past_obs = 0.1), model_mean, model_dispersion,
                       family = vnormal(), wlist = list(diag(2)), n_start = 2,
                       control = list(init_link = init_link, return_burn_in = TRUE))
    }
    expect_error(simulate(matrix(1, 2, 1)), "init_link.*2 rows and 2 columns")
    sim <- simulate(initial)
    expect_equal(sim$link_values[, 1:2], initial)
    expect_equal(sim$link_values[, 3], 1 + 0.2 * initial[, 2])
    expect_equal(sim$dispersion_values[, 1:2], matrix(1, 2, 2))

    explicit <- simulate(matrix(1 / (1 - 0.2), 2, 2))
    default <- simulate("parameter")
    expect_identical(default$observations, explicit$observations)
    expect_identical(default$link_values, explicit$link_values)
    expect_identical(default$dispersion_values, explicit$dispersion_values)
})

test_that("a model without lags accepts an initial matrix with zero columns", {
    simulate <- function(init_link) {
        withr::local_seed(42)
        glmstarma.sim(3, list(intercept = 1), list(intercept = "homogeneous"),
                      family = vpoisson(), wlist = list(diag(2)), n_start = 1,
                      control = list(init_link = init_link))
    }
    expect_error(simulate(matrix(1, 2, 1)), "init_link.*2 rows and 0 columns")
    expect_identical(simulate(matrix(numeric(0), 2, 0))$observations,
                     simulate("parameter")$observations)
})

test_that("a one-cell matrix overrides the parameter-based burn-in value", {
    withr::local_seed(42)
    sim <- glmstarma.sim(3, list(intercept = 1, past_obs = 0.2),
                         list(intercept = "homogeneous", past_obs = 0),
                         family = vpoisson("identity"), wlist = list(diag(1)), n_start = 1,
                         control = list(init_link = matrix(3), return_burn_in = TRUE))
    expect_equal(sim$link_values[1, 1], 3)
})
