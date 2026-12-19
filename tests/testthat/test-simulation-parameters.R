test_that("simulation rejects malformed parameter lists before entering native code", {
    native_call <- function(...) stop("Native code was called.")
    local_mocked_bindings(glmstarma_sim_cpp = native_call, dglmstarma_sim_cpp = native_call)
    model <- list(intercept = "homogeneous")
    weights <- list(diag(2))
    valid <- list(intercept = 1)
    simulate_glm <- function(parameters) {
        glmstarma.sim(4, parameters, model, family = vpoisson(),
                      wlist = weights, n_start = 1)
    }
    simulate_dglm <- function(parameters) {
        dglmstarma.sim(4, valid, parameters, model, model,
                       family = vquasipoisson(), wlist = weights, n_start = 1)
    }

    for (simulate in list(simulate_glm, simulate_dglm)) {
        expect_error(simulate(list(1)), "parameters.*named list")
        expect_error(simulate(list(intercept = 1, intercept = 2)), "parameters.*unique")
        expect_error(simulate(list(intercept = 1, other = 0)), "parameters.*unknown.*other")
        expect_error(simulate(list(intercept = "1")), "parameters.*intercept.*finite numeric")
        expect_error(simulate(list(intercept = NaN)), "parameters.*intercept.*finite numeric")
        expect_error(simulate(list(intercept = array(1, c(1, 1, 1)))),
                     "parameters.*intercept.*finite numeric")
        expect_error(simulate(list(intercept = c(1, 2))), "parameters.*intercept.*length 1")
        expect_error(simulate(list(intercept = 1, past_obs = 0.3)),
                     "parameters.*past_obs.*omitted")
    }
})

test_that("simulation checks coefficient values before aligning them with the mask", {
    local_mocked_bindings(glmstarma_sim_cpp = function(...) stop("Native code was called."))
    simulate <- function(coefficients, orders = c(0, 0)) {
        parameters <- list(intercept = 1)
        parameters$past_obs <- coefficients
        glmstarma.sim(4, parameters, list(intercept = "homogeneous", past_obs = orders),
                      family = vpoisson(), wlist = list(diag(2)), n_start = 2)
    }

    expect_error(simulate(NULL), "parameters.*past_obs.*required")
    expect_error(simulate(0.1), "number of active")
    expect_error(simulate(c(0.1, Inf)), "parameters.*past_obs.*finite")
    expect_error(simulate(array(0.1, c(1, 2, 1))), "parameters.*past_obs.*vector or matrix")
    expect_error(simulate(matrix(c(0.1, NA_real_, 0.2, 0.3), 2),
                          matrix(c(1, 0, 1, 1), 2)), "parameters.*past_obs.*finite")
    expect_error(simulate(NA_real_, -1), "parameters.*past_obs.*finite")
})

test_that("simulation removes empty placeholders and warns for explicitly disabled terms", {
    model <- list(intercept = "homogeneous")
    simulate <- function(parameters, model) {
        withr::local_seed(42)
        glmstarma.sim(4, parameters, model, family = vpoisson(),
                      wlist = list(diag(2)), n_start = 1)
    }
    plain <- simulate(list(intercept = 1), model)
    empty <- simulate(list(intercept = 1, past_obs = NULL,
                           past_mean = matrix(numeric(0), 0, 0),
                           covariates = numeric(0)), model)
    expect_equal(empty, plain)
    expect_identical(empty$parameters, plain$parameters)
    expect_warning(
        disabled <- simulate(list(intercept = 1, past_obs = 0.3),
                             c(model, list(past_obs = -1))),
        "past_obs.*ignored because the term has no active orders"
    )
    expect_equal(disabled, plain)
    expect_identical(disabled$parameters, plain$parameters)
})
