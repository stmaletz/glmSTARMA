test_that("binomial trial counts must be non-empty representable positive integers", {
    for (family in list(vbinomial, vquasibinomial)) {
        for (size in list(numeric(0), NULL, NA_real_, Inf, 0, 1.5,
                          .Machine$integer.max + 1, matrix(2))) {
            expect_error(family(size = size), "size")
        }
        expect_equal(family(size = .Machine$integer.max)$size, .Machine$integer.max)
    }
})

test_that("dispersion accepts a scalar, vector or non-empty matrix", {
    for (family in list(vquasipoisson, vnegative.binomial, vquasibinomial,
                       vgamma, vinverse.gaussian, vnormal)) {
        for (dispersion in list(numeric(0), matrix(numeric(0), 2, 0), array(1, c(1, 1, 1)))) {
            expect_error(family(dispersion = dispersion), "dispersion")
        }
    }
    expect_equal(vnegative.binomial(dispersion = 0)$dispersion, 0)
    expect_equal(vquasibinomial(size = c(5, 8), dispersion = 2)$dispersion, 2)
    expect_error(vquasibinomial(size = c(5, 8), dispersion = c(1, 2, 3)), "dispersion")
})

test_that("fit and simulation validate family dimensions before entering C++", {
    native_call <- function(...) stop("Native code was called.")
    local_mocked_bindings(glmstarma_cpp = native_call, dglmstarma_cpp = native_call,
                          glmstarma_sim_cpp = native_call, dglmstarma_sim_cpp = native_call)
    ts <- matrix(1:16, 2)
    weights <- list(diag(2))
    model <- list(intercept = "homogeneous", past_obs = 0, past_obs_time_lags = 2)
    parameters <- list(intercept = 1, past_obs = 0.1)

    for (dispersion in list(c(1, 2, 3), matrix(1, 3, 8), matrix(1, 2, 5), matrix(1, 2, 9))) {
        expect_error(glmstarma(ts, model, weights, vnormal(dispersion = dispersion)),
                     "dispersion")
        expect_error(dglmstarma(ts, model_mean = model, wlist = weights,
                               family = vnormal(dispersion = dispersion)), "dispersion")
    }
    expect_error(glmstarma.sim(4, parameters, model, vbinomial(size = c(5, 6, 7)),
                               weights, n_start = 2), "size.*location")
    expect_error(dglmstarma.sim(4, parameters, parameters, model, model,
                                family = vquasibinomial(size = c(5, 6, 7)),
                                wlist = weights, n_start = 2), "size.*location")
    expect_error(glmstarma.sim(4, parameters, model, vnormal(dispersion = c(1, 2, 3)),
                               weights, n_start = 2), "dispersion.*location")
    expect_error(dglmstarma.sim(4, parameters, parameters, model, model,
                                family = vnormal(dispersion = matrix(1, 3, 4)),
                                wlist = weights, n_start = 2), "dispersion.*location")
    expect_error(glmstarma.sim(4, parameters, model, vnormal(dispersion = matrix(1, 2, 4)),
                               weights, n_start = 2), "dispersion.*time")
})

test_that("dispersion matrices match the full or fitted window and site vectors", {
    ts <- matrix(c(2, 5, 4, 1, 3, 6, 5, 2, 3, 4,
                   3, 5, 7, 4, 2, 3, 4, 8, 4, 2), nrow = 2)
    model <- list(past_obs = 0, past_obs_time_lags = 2)
    fit <- function(dispersion) {
        glmstarma(ts, model, list(diag(2)), vnormal(dispersion = dispersion))
    }
    dispersion <- matrix(seq_along(ts) / 10, nrow = 2)
    full <- fit(dispersion)
    effective <- fit(dispersion[, -(1:2), drop = FALSE])
    expect_equal(coef(effective), coef(full))
    expect_equal(residuals(effective, "pearson", ignore_dispersion = FALSE),
                 residuals(full, "pearson", ignore_dispersion = FALSE))
    expect_equal(residuals(effective, "pearson", drop_init = FALSE,
                           ignore_dispersion = FALSE)[, 1:2],
                 residuals(effective, drop_init = FALSE)[, 1:2])
    expect_equal(residuals(effective, "deviance"), residuals(effective))
    expect_equal(residuals(effective, "deviance", ignore_dispersion = FALSE),
                 residuals(effective) / sqrt(dispersion[, -(1:2), drop = FALSE]))
    expect_error(predict(full, type = "sample"), "dispersion.*time")
    expect_equal(predict(effective), predict(full))

    by_site <- fit(c(1, 2))
    one_column <- fit(matrix(c(1, 2)))
    expect_equal(coef(one_column), coef(by_site))
    expect_equal(residuals(one_column, "pearson", ignore_dispersion = FALSE),
                 residuals(by_site, "pearson", ignore_dispersion = FALSE))
})

test_that("scalar quasi-binomial dispersion applies to each location's trial count", {
    simulate <- function(dispersion) {
        withr::local_seed(42)
        glmstarma.sim(8, list(intercept = 1), list(intercept = "homogeneous"),
                      family = vquasibinomial(size = c(5, 8), dispersion = dispersion),
                      wlist = list(diag(2)), n_start = 1)
    }
    expect_identical(simulate(2)$observations, simulate(c(2, 2))$observations)
})
