test_that("fitting rejects invalid spatial weights before calling C++", {
    local_mocked_bindings(glmstarma_cpp = function(...) stop("Native code was called."))
    ts <- matrix(1:8, 2)
    fit <- function(weights, feedback = NULL) {
        glmstarma(ts, family = vpoisson(), wlist = weights, wlist_past_mean = feedback)
    }
    expect_error(fit(NULL), "'wlist'.*non-empty list")
    expect_error(fit(list()), "'wlist'.*non-empty list")
    expect_error(fit(list(diag(2)), list()), "'wlist_past_mean'.*non-empty list")
    expect_error(fit(list(cbind(diag(2), 0))), "'wlist'.*matrix 1.*square")
    expect_error(fit(list(matrix(numeric(0), 0, 0))), "'wlist'.*matrix 1.*non-empty")
    expect_error(fit(list(matrix("0", 2, 2))), "'wlist'.*matrix 1.*numeric")
    expect_error(fit(list(matrix(1i, 2, 2))), "'wlist'.*matrix 1.*numeric")
    expect_error(fit(list(diag(2), diag(3))), "'wlist'.*matrix 2.*2 rows and 2 columns")
    expect_error(fit(list(diag(2)), list(diag(3))),
                 "'wlist_past_mean'.*matrix 1.*2 rows and 2 columns")

    for (value in c(NA_real_, NaN, Inf, -Inf)) {
        weights <- diag(2)
        weights[1, 2] <- value
        expect_error(fit(list(weights)), "'wlist'.*matrix 1.*finite")
    }
    expect_error(fit(list(-diag(2))), "'wlist'.*matrix 1.*non-negative")
})

test_that("all fitting and simulation wrappers identify invalid optional weight arguments", {
    native_call <- function(...) stop("Native code was called.")
    local_mocked_bindings(dglmstarma_cpp = native_call, glmstarma_sim_cpp = native_call,
                          dglmstarma_sim_cpp = native_call)
    ts <- matrix(1:8, 2)
    model <- list(intercept = "homogeneous")
    parameters <- list(intercept = 1)
    weights <- list(diag(2))

    expect_error(dglmstarma(ts, wlist = weights, family = vquasipoisson(),
                           wlist_past_dispersion = list(cbind(diag(2), 0))),
                 "'wlist_past_dispersion'.*square")
    expect_error(glmstarma.sim(4, parameters, model, family = vpoisson(), wlist = weights,
                               wlist_covariates = list(), n_start = 1),
                 "'wlist_covariates'.*non-empty list")
    expect_error(dglmstarma.sim(4, parameters, parameters, model, model,
                                family = vquasipoisson(), wlist = weights,
                                wlist_pseudo_obs = list(diag(3)), n_start = 1),
                 "'wlist_pseudo_obs'.*2 rows and 2 columns")
})

test_that("valid spatial weights keep the normalization warning and optional fallback", {
    ts <- matrix(c(2, 5, 4, 1, 3, 6, 5, 2, 3, 4,
                   3, 5, 7, 4, 2, 3, 4, 8, 4, 2), nrow = 2)
    weights <- list(matrix(c(1L, 0L, 0L, 1L), 2))
    fit <- function(feedback) {
        glmstarma(ts, list(past_obs = 0, past_mean = 0), weights, vpoisson(),
                  wlist_past_mean = feedback)
    }

    expect_equal(coef(fit(NULL)), coef(fit(weights)))
    expect_warning(fit(list(diag(2) / 2)), "'wlist_past_mean'.*not normalized")
})

test_that("sparse spatial weights are checked and can be mixed with dense weights", {
    skip_if_not_installed("Matrix")
    sparse <- Matrix::sparseMatrix(i = 1:2, j = 1:2, x = c(1, 1))
    ts <- matrix(c(2, 5, 4, 1, 3, 6, 5, 2, 3, 4,
                   3, 5, 7, 4, 2, 3, 4, 8, 4, 2), nrow = 2)
    swapped <- matrix(c(0, 1, 1, 0), 2)
    fit <- function(weights) {
        glmstarma(ts, list(past_obs = 1), weights, vpoisson(),
                  control = list(sparsity_threshold = 1))
    }
    expect_equal(coef(fit(list(sparse, swapped))), coef(fit(list(diag(2), swapped))))

    invalid <- Matrix::sparseMatrix(i = 1:2, j = 1:2, x = c(Inf, 1))
    expect_error(fit(list(invalid, swapped)), "'wlist'.*matrix 1.*finite")
})

test_that("the dense backend accepts dgCMatrix weights in any list position", {
    skip_if_not_installed("Matrix")
    ts <- matrix(c(2, 5, 4, 1, 3, 6, 5, 2, 3, 4,
                   3, 5, 7, 4, 2, 3, 4, 8, 4, 2), nrow = 2)
    identity <- diag(2)
    neighbors <- matrix(c(0.2, 0.6, 0.8, 0.4), 2)
    sparse_identity <- Matrix::sparseMatrix(i = 1:2, j = 1:2, x = c(1, 1))
    sparse_neighbors <- Matrix::sparseMatrix(i = c(1, 2, 1, 2), j = c(1, 1, 2, 2),
                                             x = as.vector(neighbors))
    model <- list(intercept = "homogeneous", past_obs = 1)
    parameters <- list(intercept = 1, past_obs = c(0.1, 0.2))

    for (control in list(list(use_sparsity = FALSE), list(sparsity_threshold = 0))) {
        fit <- function(weights) {
            glmstarma(ts, model, weights, vpoisson(), control = control)
        }
        simulate <- function(weights) {
            withr::local_seed(42)
            glmstarma.sim(4, parameters, model, vpoisson(), weights, n_start = 1,
                          control = control)
        }
        dense_fit <- fit(list(identity, neighbors))
        dense_sim <- simulate(list(identity, neighbors))

        for (weights in list(list(sparse_identity, neighbors), list(identity, sparse_neighbors))) {
            mixed_fit <- fit(weights)
            expect_equal(mixed_fit$design_matrix, dense_fit$design_matrix)
            expect_equal(coef(mixed_fit), coef(dense_fit))
            expect_equal(predict(mixed_fit, n.ahead = 2), predict(dense_fit, n.ahead = 2))

            mixed_sim <- simulate(weights)
            expect_identical(mixed_sim$observations, dense_sim$observations)
            expect_equal(mixed_sim$link_values, dense_sim$link_values)
        }
    }
})
