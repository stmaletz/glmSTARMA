test_that("GLM fitting keeps original positions of active covariates", {
    ts <- matrix(c(2, 5, 4, 1, 3, 6, 5, 2, 3, 4,
                   3, 5, 7, 4, 2, 3, 4, 8, 4, 2), nrow = 2)
    trend <- SpatialConstant(seq_len(ncol(ts)) / ncol(ts))
    season <- SpatialConstant(rep(c(1, 0), 5))
    fit <- function(orders, covariates) {
        glmstarma(ts, model = list(covariates = orders), wlist = list(diag(2)),
                  family = vpoisson(), covariates = covariates)
    }

    masked <- fit(c(-1, 0), list(season, trend))
    reduced <- fit(0, list(X2 = trend))
    expect_equal(masked$model$covariates, reduced$model$covariates)
    expect_equal(masked$design_matrix, reduced$design_matrix)
    expect_equal(coef(masked), coef(reduced))
    expect_equal(fit(c(-1, 0), list(trend))$design_matrix, reduced$design_matrix)

    expect_equal(fit(c(-1, NA), list(season, trend))$design_matrix,
                 fit(NULL, NULL)$design_matrix)
})

test_that("DGLM fitting aligns covariates in both model components", {
    ts <- matrix(c(2, 5, 4, 1, 3, 6, 5, 2, 3, 4,
                   3, 5, 7, 4, 2, 3, 4, 8, 4, 2), nrow = 2)
    trend <- SpatialConstant(seq_len(ncol(ts)) / ncol(ts))
    season <- SpatialConstant(rep(c(1, 0), 5))
    fit <- function(orders, covariates) {
        dglmstarma(ts, model_mean = list(covariates = orders),
                   model_dispersion = list(covariates = orders),
                   covariates_mean = covariates, covariates_dispersion = covariates,
                   family = vquasipoisson(), wlist = list(diag(2)),
                   control = list(max_fits = 1, print_progress = FALSE))
    }

    masked <- fit(c(-1, 0), list(season = season, trend = trend))
    reduced <- fit(0, list(trend = trend))
    for (part in c("mean", "dispersion")) {
        expect_equal(masked[[part]]$design_matrix, reduced[[part]]$design_matrix)
        expect_equal(masked[[part]]$coefficients, reduced[[part]]$coefficients)
    }
})

test_that("GLM simulation aligns matrix coefficients with a binary covariate mask", {
    trend <- SpatialConstant(seq_len(8) / 8)
    season <- SpatialConstant(rep(c(1, 0), 4))
    excluded <- SpatialConstant(seq_len(9))
    simulate <- function(orders, covariates, coefficients) {
        withr::local_seed(42)
        parameters <- list(intercept = 1)
        parameters$covariates <- coefficients
        model <- list(intercept = "homogeneous")
        model$covariates <- orders
        glmstarma.sim(8, parameters, model,
                      family = vpoisson(), wlist = list(diag(2)),
                      covariates = covariates, n_start = 1)
    }

    mask <- rbind(c(1, 0, 1), c(0, 0, 0))
    masked <- simulate(mask, list(trend = trend, excluded, season),
                       rbind(c(0.3, 0, 0.2), c(0, 0, 0)))
    reduced <- simulate(c(0, 0), list(trend = trend, X3 = season), c(0.3, 0.2))
    expect_equal(masked$observations, reduced$observations)
    expect_equal(masked$link_values, reduced$link_values)
    expect_equal(masked$model$covariates, reduced$model$covariates)
    expect_identical(masked$parameters$covariates, reduced$parameters$covariates)

    expect_warning(
        ignored <- simulate(mask, list(trend = trend, excluded, season),
                            rbind(c(0.3, 4, 0.2), c(0, 0, 2))),
        "Some parameters are non-zero but ignored due to zero orders"
    )
    expect_equal(ignored, masked)
    expect_equal(simulate(c(-1, NA), list(trend, season), matrix(0, ncol = 2)),
                 simulate(NULL, list(), NULL))
})

test_that("DGLM simulation aligns covariate coefficients in both model components", {
    trend <- SpatialConstant(seq_len(8) / 8)
    season <- SpatialConstant(rep(c(1, 0), 4))
    simulate <- function(orders, covariates, coefficients) {
        withr::local_seed(42)
        model <- list(intercept = "homogeneous", covariates = orders)
        dglmstarma.sim(8, list(intercept = 1, covariates = coefficients),
                       list(intercept = 0, covariates = coefficients),
                       model_mean = model, model_dispersion = model,
                       family = vquasipoisson(sampling_method = "negbin"),
                       wlist = list(diag(2)), covariates_mean = covariates,
                       covariates_dispersion = covariates, n_start = 1)
    }

    masked <- simulate(c(-1, 0), list(season, trend), matrix(c(0, 0.2), nrow = 1))
    reduced <- simulate(0, list(X2 = trend), matrix(0.2))
    expect_equal(masked, reduced)
})

test_that("active covariate orders require data before entering native code", {
    native_call <- function(...) stop("Native code was called.")
    local_mocked_bindings(
        glmstarma_cpp = native_call, dglmstarma_cpp = native_call,
        glmstarma_sim_cpp = native_call, dglmstarma_sim_cpp = native_call
    )
    ts <- matrix(1:8, nrow = 2)
    wlist <- list(diag(2))
    model <- list(intercept = "homogeneous", covariates = 0)
    parameters <- list(intercept = 1, covariates = 0.2)
    message <- "Covariate data must be supplied for active covariate orders"

    expect_error(glmstarma(ts, model, wlist, family = vpoisson()), message)
    expect_error(dglmstarma(ts, model_dispersion = model,
                           family = vquasipoisson(), wlist = wlist), message)
    expect_error(glmstarma.sim(4, parameters, model, family = vpoisson(),
                               wlist = wlist, n_start = 1), message)
    expect_error(dglmstarma.sim(4, parameters, list(intercept = 0), model_mean = model,
                                model_dispersion = list(intercept = "homogeneous"),
                                family = vquasipoisson(), wlist = wlist,
                                n_start = 1), message)
})

test_that("used covariate values must be real and finite", {
    family <- vpoisson("log")
    for (bad_value in c(NA_real_, NaN, Inf, -Inf)) {
        covariate <- matrix(c(1, 2, 3, bad_value), nrow = 2)
        expect_error(covariate_check(list(covariate), 2, 2, family),
                     "Covariate values must be finite")
    }
    expect_error(covariate_check(list(matrix(1 + 2i, 2, 2)), 2, 2, family),
                 "Covariate matrices must be real numeric")
    expect_error(covariate_check(list(structure(c(1, Inf), class = "time_constant",
                                                const = "time")), 2, 2, family),
                 "Covariate values must be finite")
    expect_error(covariate_check(list(structure(c(1, NA_real_), class = "spatial_constant",
                                                const = "space")), 2, 2, family),
                 "Covariate values must be finite")
})

test_that("extra covariate matrix columns are reported and ignored", {
    ts <- matrix(c(2, 5, 4, 1, 3, 6, 5, 2), nrow = 2)
    covariate <- matrix(seq_along(ts) / length(ts), nrow = 2)
    fit <- function(x) {
        glmstarma(ts, wlist = list(diag(2)), family = vpoisson("identity"),
                  covariates = list(trend = x))
    }
    expect_warning(fit_with_extra <- fit(cbind(covariate, c(Inf, -1))),
                   "Covariate matrices have more time-points than required")
    expect_equal(coef(fit_with_extra), coef(fit(covariate)))
})
