test_that("fits reject spatial weights for the wrong number of locations", {
    ts <- rbind(c(2, 4, 5), c(3, 5, 6))
    weights <- list(diag(3))

    expect_error(glmstarma(ts, wlist = weights, family = vpoisson()),
                 "number of rows.*match the dimension")
    expect_error(dglmstarma(ts, wlist = weights, family = vquasipoisson()),
                 "number of rows.*match the dimension")
})

test_that("control options in dots must be named and tolerances must be non-missing", {
    ts <- matrix(1:6, nrow = 2L)
    expect_error(glmstarma(ts, list(), list(diag(2)), vpoisson(), NULL, NULL, NULL, TRUE),
                 "Control options supplied through '...' must be named.", fixed = TRUE)
    expect_error(glmstarma.control(abstol = NA_real_), "single non-missing numeric value")
})

test_that("fitting checks the form of model orders before constructing a design", {
    ts <- matrix(1:12, nrow = 2L)
    fit <- function(model, covariates = NULL) {
        glmstarma(ts, model, wlist = list(diag(2)), family = vpoisson(),
                   covariates = covariates)
    }

    expect_error(fit(1L), "'model' must be a list.")
    expect_error(fit(list(past_obs = "zero")), "orders must be numeric or logical")
    expect_error(fit(list(past_obs = array(1, c(1, 1, 1)))), "orders must be a vector or matrix")
    expect_error(fit(list(past_obs = 0, past_obs_time_lags = c(1, 2))),
                 "does not match the number of orders")
    expect_error(fit(list(past_obs = -2)), "orders must be NA or >= -1")
    expect_error(fit(list(past_obs = matrix(1, 1, 2), past_obs_time_lags = 1)),
                 "does not match the number of columns")
    expect_error(fit(list(past_obs = matrix(2))), "Orders must be binary")
    expect_error(fit(list(covariates = c(0, 0)), covariates = list(matrix(1, 2, 6))),
                 "orders for covariates do not match")
})

test_that("simulation requires an explicit intercept and compatible coefficient masks", {
    simulate <- function(model) {
        glmstarma.sim(3L, list(intercept = 1), model, family = vpoisson(),
                       wlist = list(diag(2)), n_start = 1L)
    }

    expect_error(simulate(1L), "'model' must be a list.")
    expect_error(simulate(list()), "Intercept specification is missing")
    expect_error(glmSTARMA:::param_check("coefficient", matrix(1)),
                 "Parameters must be numeric")
    expect_error(glmSTARMA:::param_check(matrix(1), orders = 1L),
                 "orders must also be a matrix")
})

test_that("fit inputs identify invalid time dimensions and nonnumeric covariates", {
    ts <- matrix(1:12, nrow = 2L)
    weights <- list(diag(2))
    expect_error(glmstarma(ts, wlist = weights, family = vnormal(dispersion = matrix(1, 2, 2))),
                 "dispersion.*must have 1, 6 time columns")
    expect_error(glmstarma(ts, wlist = weights, family = vpoisson(),
                           covariates = list(matrix("value", 2, 6))),
                 "Covariate matrices must be real numeric")
    bad_constant <- structure(c("a", "b"), class = "time_constant", const = "time")
    expect_error(glmstarma(ts, wlist = weights, family = vpoisson(),
                           covariates = list(bad_constant)),
                 "Covariate values must be real numeric")
    expect_error(glmSTARMA:::check_dispersion_dimensions(matrix(numeric(), 2, 0), 2L),
                 "dispersion.*at least one time columns")
})

test_that("sparse weight validation explains the Matrix dependency", {
    skip_if_not_installed("Matrix")
    weights <- list(Matrix::sparseMatrix(i = 1:2, j = 1:2, x = 1))
    require_namespace <- base::requireNamespace
    local_mocked_bindings(
        requireNamespace = function(package, ...) {
            if (identical(package, "Matrix")) return(FALSE)
            require_namespace(package, ...)
        },
        .package = "base"
    )

    expect_error(glmSTARMA:::wlist_check(weights), "requires the 'Matrix' package", fixed = TRUE)
})
