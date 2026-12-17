# Supply inputs directly to the registered native entry point when exercising
# guards that the public simulation wrapper also enforces.
simulate_native <- function(family, weights = list(diag(2)), copula = NULL,
                            ntime = 3L, control = glmstarma_sim.control()) {
    glmSTARMA:::glmstarma_sim_cpp(
        n_obs_in_time = ntime, parameters = list(intercept = 1),
        model = list(intercept = "homogeneous"), wlist_ar = weights,
        wlist_ma = NULL, family = family, covariates = list(),
        wlist_covariates = NULL, copula_obj = copula, n_start = 1L, control = control
    )
}

test_that("native simulation validates lengths, initial links and family dimensions", {
    family <- vpoisson()
    expect_error(simulate_native(family, ntime = 0L), "each be a positive integer")
    expect_error(simulate_native(family, control = glmstarma_sim.control(init_link = matrix(0))),
                 "init_link.*must match")
    expect_error(simulate_native(vbinomial("logit", size = c(3, 4, 5))),
                 "trial counts do not match the number of rows")
})

test_that("native spatial weight conversion rejects unsupported sparse classes", {
    skip_if_not_installed("Matrix")
    invalid <- Matrix::Diagonal(2)
    message <- "Sparse matrices must be of class 'dgCMatrix'."

    expect_error(simulate_native(vpoisson(), list(invalid)), message, fixed = TRUE)
    expect_error(simulate_native(vpoisson(), list(diag(2), invalid)), message, fixed = TRUE)
    expect_error(simulate_native(vpoisson(), list(diag(2), invalid),
                                 control = glmstarma_sim.control(use_sparsity = FALSE)),
                 message, fixed = TRUE)
})

test_that("native simulation requires fixed dispersion when a model supplies no new values", {
    dispersion <- matrix(1, 2, 2)
    copula <- copula::normalCopula(0.4)
    families <- list(vgamma("log", dispersion = dispersion),
                     vinverse.gaussian("log", dispersion = dispersion),
                     vnegative.binomial("log", dispersion = dispersion),
                     vnormal(dispersion = dispersion),
                     vquasibinomial("logit", size = 4, dispersion = dispersion),
                     vquasipoisson("log", dispersion = dispersion))

    for (family in families) {
        expect_error(simulate_native(family), "Dispersion is not constant", fixed = TRUE)
        expect_error(simulate_native(family, copula = copula), "Dispersion is not constant",
                     fixed = TRUE)
    }
})

test_that("Gaussian simulations scale independent draws by each location's dispersion", {
    withr::local_seed(217)
    means <- c(2, 3)
    dispersions <- c(0.5, 2)
    simulate <- function(dispersion) {
        set.seed(217)
        glmstarma.sim(6L, list(intercept = means), list(intercept = "inhomogeneous"),
                       family = vnormal(dispersion = dispersion), wlist = list(diag(2)), n_start = 1L)
    }
    unit <- simulate(1)$observations
    by_location <- simulate(dispersions)$observations

    expect_equal(by_location, means + sqrt(dispersions) * (unit - means))
})

test_that("parameter-based feedback requires a finite initial link", {
    ts <- rbind(c(2, 3, 1, 4, 2, 5), c(3, 4, 2, 6, 5, 3))

    starts <- list(list(intercept = 1, past_obs = 0.5, past_mean = 0.5),
                   list(intercept = .Machine$double.xmax, past_obs = 0.25, past_mean = 0.25))
    for (start in starts) {
        expect_error(glmstarma(ts, list(past_obs = 0, past_mean = 0), list(diag(2)), vnormal(),
                               init_link = "parameter", parameter_init = start),
                     "requires finite initial link values")
    }
})

test_that("native forecasting checks the supplied response dimensions", {
    ts <- matrix(1:12, nrow = 2L)
    fit <- glmstarma(ts, wlist = list(diag(2)), family = vpoisson())

    expect_error(glmSTARMA:::glmstarma_predict(
        n_ahead = 1L, pred_type = "response", ts = ts, covariate_list = list(),
        model = fit$model, wlist_ar = fit$wlist_ar, wlist_ma = NULL, wlist_covariates = NULL,
        family = fit$family, new_covariates = NULL, new_obs = matrix(1, 2, 2),
        fitted_values = fit$fitted.values, control = fit$control,
        parameter_est = fit$coefficients_list, copula_obj = NULL
    ), "newobs dimensions do not match")
})

test_that("native forecasting rejects work matrices beyond the supported size", {
    limit <- .Machine$integer.max
    # A zero-column history represents the dimension without allocating any observations.
    history <- matrix(numeric(), nrow = limit, ncol = 0L)
    empty <- matrix(numeric(), 0, 0)
    model <- list(intercept = "homogeneous")
    fit <- structure(list(
        mean = list(ts = history, model = model, family = vquasipoisson(),
                    wlist_ar = list(diag(2)), covariates = list(), fitted.values = empty,
                    coefficients_list = list(intercept = 1)),
        dispersion = list(ts = empty, model = model, family = vgamma(), covariates = list(),
                          pseudo_type = "deviance", fitted.values = empty,
                          coefficients_list = list(intercept = 1)),
        control = dglmstarma.control()
    ), class = "dglmstarma")

    expect_error(predict(fit, n.ahead = limit), "Prediction matrix exceeds the supported matrix size.",
                 fixed = TRUE)
})

test_that("a native fit uses an initial coefficient vector in model order", {
    ts <- matrix(c(1, 4, 2, 3, 5, 6), nrow = 2L)
    control <- glmstarma.control(maxit = 1L)
    control$parameter_init <- 2
    fit <- glmSTARMA:::glmstarma_cpp(
        ts = ts, covariate_list = list(), model = list(intercept = "homogeneous"),
        wlist_ar = list(diag(2)), wlist_ma = NULL, wlist_covariates = NULL,
        family = vnormal(dispersion = 1), control = control
    )

    expect_equal(drop(fit$coefficients), 2)
})

test_that("native Poisson and binomial sampling ignore a supplied dispersion vector", {
    withr::local_seed(217)
    model <- list(intercept = "inhomogeneous")
    weights <- list(diag(2))
    links <- c(0.1, 0.6)
    sizes <- c(8, 10)

    for (use_copula in c(FALSE, TRUE)) {
        copula_name <- if (use_copula) "normal" else NULL
        copula_param <- if (use_copula) 0.4 else NULL
        copula_object <- if (use_copula) copula::normalCopula(0.4) else NULL
        families <- list(vpoisson("identity", copula = copula_name, copula_param = copula_param),
                         vbinomial("identity", size = sizes, copula = copula_name,
                                   copula_param = copula_param))

        for (family in families) {
            set.seed(217)
            fixed <- glmstarma.sim(6L, list(intercept = links), model, family = family,
                                   wlist = weights, n_start = 1L)
            set.seed(217)
            # Exercise the common native sampling interface with explicit dispersion.
            native <- glmSTARMA:::dglmstarma_sim_cpp(
                n_obs_in_time = 6L, parameters_mean = list(intercept = links),
                parameters_dispersion = list(intercept = c(1, 3)),
                mean_family = family, dispersion_family = vgamma("identity"),
                mean_model = model, dispersion_model = model, pseudo_observations_type = "deviance",
                wlist = weights, mean_covariates = list(), dispersion_covariates = list(),
                wlist_past_mean = NULL, wlist_covariates = NULL, wlist_ar_dispersion = NULL,
                wlist_past_mean_dispersion = NULL, wlist_covariates_dispersion = NULL,
                control = glmstarma_sim.control(), copula_obj_mean = copula_object, n_start = 1L
            )
            expect_identical(native$observations, fixed$observations)

            observed <- native$observations
            mu <- rep(links, ncol(observed))
            if (family$distribution == "binomial") {
                reference <- stats::binomial()$dev.resids(as.vector(observed / sizes), mu,
                                                          rep(sizes, ncol(observed)))
            } else {
                reference <- stats::poisson()$dev.resids(as.vector(observed), mu,
                                                         rep(1, length(observed)))
            }
            expect_equal(as.vector(native$pseudo_observations), reference)
        }
    }
})
