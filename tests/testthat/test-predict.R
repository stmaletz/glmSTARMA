test_that("the first time-varying covariate is used for prediction", {
    observations <- rbind(c(2, 4, 6, 9), c(3, 5, 8, 10))
    trend <- rbind(c(0, 1, 2, 3), c(0.5, 1.5, 2.5, 3.5))
    future <- matrix(c(4, 4.5, 5, 5.5), nrow = 2)
    fit <- glmstarma(observations, wlist = list(diag(2)), family = vpoisson(),
                    covariates = list(trend = trend))
    coefficients <- coef(fit)

    expect_equal(predict(fit, n.ahead = 2, type = "link", newxreg = list(trend = future)),
                 coefficients[1] + coefficients[2] * future)
    expect_warning(
        fallback <- predict(fit, n.ahead = 2, type = "link"),
        "The last known values will be used for prediction."
    )
    expect_equal(fallback, coefficients[1] + coefficients[2] * trend[, c(4, 4)])
})

test_that("prediction updates only time-varying covariates in a mixed list", {
    observations <- rbind(c(2, 4, 6, 9), c(3, 5, 8, 10))
    trend <- rbind(c(0, 1, 2, 3), c(0.5, 1.5, 2.5, 3.5))
    site <- c(0, 1)
    future <- matrix(c(4, 4.5), nrow = 2)
    fit <- glmstarma(observations, wlist = list(diag(2)), family = vpoisson(),
                    covariates = list(trend = trend, site = TimeConstant(site)))
    coefficients <- coef(fit)

    prediction <- predict(fit, type = "link",
                          newxreg = list(site = TimeConstant(c(1, 0)), trend = future))
    expect_equal(prediction, coefficients[1] + coefficients[2] * future + coefficients[3] * site)
})

test_that("DGLM dispersion forecasts align all histories to the observation times", {
    observations <- matrix(c(2, 5, 4, 1, 3, 6, 5, 2, 3, 4,
                             3, 5, 7, 4, 2, 3, 4, 8, 4, 2), nrow = 2)
    trend <- matrix(seq_along(observations) / length(observations), nrow = 2)
    future <- matrix(c(1.05, 1.1, 1.2, 1.3), nrow = 2)
    initial <- list(intercept = 0.2, past_obs = matrix(0.4), past_mean = matrix(0.25),
                    covariates = matrix(0.3))

    for (drop_mean_lag in c(FALSE, TRUE)) {
        fit <- dglmstarma(observations, model_mean = list(past_obs = 0),
                          model_dispersion = list(past_obs = 0, past_mean = 0),
                          family = vquasipoisson(), wlist = list(diag(2)),
                          covariates_dispersion = list(trend = trend),
                          control = list(drop_max_mean_lag = drop_mean_lag,
                                         parameter_init_dispersion = initial,
                                         max_fits = 1, maxit = 1L, use_backtracking = FALSE,
                                         print_progress = FALSE))
        parameters <- coef(fit, asList = TRUE)$dispersion
        pseudo <- fit$dispersion$ts
        dispersion <- fit$dispersion$fitted.values
        baseline <- drop(parameters$intercept) +
            drop(parameters$past_obs) * log1p(pseudo[, ncol(pseudo)]) +
            drop(parameters$past_mean) * log(dispersion[, ncol(dispersion)])
        trend_coefficient <- drop(parameters$covariates)

        expect_warning(fallback <- predict(fit, type_dispersion = "link"),
                       "The last known values will be used for prediction.")
        expect_equal(fallback$dispersion[, 1],
                     baseline + trend_coefficient * trend[, ncol(trend)])

        forecast <- predict(fit, n.ahead = 2, type_dispersion = "link",
                            newxreg_dispersion = list(trend = future))
        expected <- baseline + trend_coefficient * future[, 1]
        expect_equal(forecast$dispersion[, 1], expected)

        if (drop_mean_lag) {
            fit$dispersion$fitted.values <- dispersion[, -1, drop = FALSE]
            forecast <- predict(fit, n.ahead = 2, type_dispersion = "link",
                                newxreg_dispersion = list(trend = future))
            expect_equal(forecast$dispersion[, 1], expected)
        }
    }
})

test_that("DGLM forecasts calculate pseudo-observations from the conditional mean", {
    withr::local_seed(42)
    observations <- matrix(c(2, 5, 4, 1, 3, 6, 5, 2, 3, 4,
                             3, 5, 7, 4, 2, 3, 4, 8, 4, 2), nrow = 2)
    future <- matrix(c(10, 8), nrow = 2)
    family <- vquasipoisson(sampling_method = "negbin")
    initial <- list(intercept = log(2), past_obs = matrix(0.35))

    for (pseudo_type in c("deviance", "pearson")) {
        fit <- dglmstarma(observations, model_dispersion = list(past_obs = 0),
                          family = family, wlist = list(diag(2)),
                          pseudo_observations = pseudo_type,
                          control = list(parameter_init_dispersion = initial,
                                         max_fits = 1, maxit = 1L, use_backtracking = FALSE,
                                         print_progress = FALSE))
        conditional_mean <- predict(fit)$mean[, 1]
        parameters <- coef(fit, asList = TRUE)$dispersion
        next_dispersion_link <- function(observed) {
            pseudo <- if (pseudo_type == "deviance") {
                family$dev.resids(observed, conditional_mean, 1, ignore_dispersion = TRUE)
            } else {
                (observed - conditional_mean)^2 / conditional_mean
            }
            drop(parameters$intercept) + drop(parameters$past_obs) * log1p(pseudo)
        }

        for (type in c("response", "link", "sample")) {
            prediction <- predict(fit, n.ahead = 2, type = type, type_dispersion = "link",
                                  newobs = future)
            expect_equal(prediction$dispersion[, 2], next_dispersion_link(future[, 1]),
                         info = paste(pseudo_type, type))
        }

        prediction <- predict(fit, n.ahead = 2, type = "sample", type_dispersion = "link")
        expect_equal(prediction$dispersion[, 2], next_dispersion_link(prediction$mean[, 1]),
                     info = pseudo_type)
    }
})

test_that("prediction horizons are checked before allocating matrices", {
    observations <- rbind(c(2, 4, 6, 9), c(3, 5, 8, 10))
    weights <- list(diag(2))
    glm <- glmstarma(observations, wlist = weights, family = vpoisson())
    dglm <- dglmstarma(observations, wlist = weights, family = vquasipoisson(),
                       control = list(print_progress = FALSE, max_fits = 1))

    for (fit in list(glm, dglm)) {
        for (horizon in list(1.5, -1, numeric(0), c(1, 2), NA_real_, .Machine$integer.max)) {
            expect_error(predict(fit, n.ahead = horizon), "n[.]ahead")
        }
    }
    expect_equal(dim(predict(glm, n.ahead = 0)), c(2, 0))
    expect_equal(dim(predict(dglm, n.ahead = 0)$dispersion), c(2, 0))
})

test_that("negative binomial dispersion forecasts use the stored feedback link", {
    observations <- matrix(c(2, 5, 4, 1, 3, 6, 5, 2, 3, 4,
                             3, 5, 7, 4, 2, 3, 4, 8, 4, 2), nrow = 2)
    fit <- dglmstarma(observations, model_dispersion = list(past_obs = 0, past_mean = 0),
                      family = vnegative.binomial(), wlist = list(diag(2)),
                      control = list(parameter_init_dispersion = list(
                                         intercept = -0.6, past_obs = matrix(0.1),
                                         past_mean = matrix(0.3)),
                                     max_fits = 1, maxit = 1L, use_backtracking = FALSE,
                                     print_progress = FALSE))
    parameters <- coef(fit, asList = TRUE)$dispersion
    pseudo <- fit$dispersion$ts
    link_history <- fit$dispersion$link_values
    expected <- drop(parameters$intercept) +
        drop(parameters$past_obs) * log1p(pseudo[, ncol(pseudo)]) +
        drop(parameters$past_mean) * link_history[, ncol(link_history)]

    expect_equal(fitted(fit, return_value = "dispersion", drop_init = FALSE)[, ncol(observations)],
                 c(0, 0))
    expect_equal(predict(fit, type_dispersion = "link")$dispersion[, 1], expected)
    expect_equal(predict(fit)$dispersion[, 1], exp(expected))
})

test_that("negative binomial forecast sampling uses the modelled count dispersion", {
    withr::local_seed(42)
    observations <- rbind(c(2, 4, 6, 3), c(3, 8, 11, 5))
    means <- c(4, 7)
    pseudo_means <- c(0.8, 2.4)
    family <- vnegative.binomial(copula = "normal", copula_param = 0.4)
    model <- list(intercept = "inhomogeneous")
    fit <- dglmstarma(observations, model_mean = model, model_dispersion = model,
                      family = family, wlist = list(diag(2)),
                      control = list(parameter_init = list(intercept = log(means)),
                                     parameter_init_dispersion = list(intercept = log(pseudo_means)),
                                     max_fits = 1, maxit = 1L, use_backtracking = FALSE,
                                     print_progress = FALSE))

    copula_model <- copula::ellipCopula("normal", param = 0.4, dim = 2)
    uniforms <- drop(copula::rCopula(1, copula_model))
    dispersion <- (pseudo_means[2] - 1) / means[2]
    expected <- c(qpois(uniforms[1], means[1]),
                  qnbinom(uniforms[2], size = 1 / dispersion, mu = means[2]))

    set.seed(42)
    prediction <- predict(fit, type = "sample")
    expect_equal(prediction$mean[, 1], expected)
    expect_equal(prediction$dispersion[, 1], pseudo_means)
})

test_that("GLM forecast sampling uses the dispersion from the fit", {
    withr::local_seed(42)
    observations <- matrix(rep(c(0, 10, 0, 15), 5), nrow = 2)
    weights <- list(diag(2))

    for (specified_dispersion in list(NULL, 0.2)) {
        family <- vnegative.binomial(dispersion = specified_dispersion)
        fit <- glmstarma(observations, wlist = weights, family = family)
        dispersion <- if (is.null(specified_dispersion)) fit$dispersion else specified_dispersion
        expect_gt(dispersion, 0)
        means <- predict(fit, n.ahead = 3)

        set.seed(42)
        expected <- matrix(rnbinom(length(means), size = 1 / dispersion, mu = as.vector(means)),
                           nrow = nrow(means))
        set.seed(42)
        expect_equal(predict(fit, n.ahead = 3, type = "sample"), expected)
        expect_identical(fit$family$dispersion, family$dispersion)
    }
})

test_that("known observations can cover part of the forecast horizon", {
    observations <- rbind(c(2, 4, 6, 9), c(3, 5, 8, 10))
    weights <- list(diag(2))
    model <- list(past_obs = 0)
    initial <- list(intercept = 1, past_obs = matrix(0.2))
    glm <- glmstarma(observations, model, wlist = weights, family = vpoisson(),
                     control = list(parameter_init = initial, maxit = 1L))
    dglm <- dglmstarma(observations, model_mean = model, wlist = weights,
                       family = vquasipoisson(),
                       control = list(parameter_init = initial, maxit = 1L,
                                      max_fits = 1, print_progress = FALSE))
    known <- matrix(c(8L, 2L), nrow = 2)
    empty <- matrix(numeric(0), nrow = 2, ncol = 0)

    for (fit in list(glm, dglm)) {
        parameters <- coef(fit, asList = TRUE)
        if (inherits(fit, "dglmstarma")) parameters <- parameters$mean
        next_mean <- function(previous) {
            exp(drop(parameters$intercept) + drop(parameters$past_obs) * log1p(previous))
        }
        expected <- cbind(next_mean(observations[, ncol(observations)]),
                          next_mean(known[, 1]), next_mean(next_mean(known[, 1])))

        prediction <- predict(fit, n.ahead = 3, newobs = known)
        if (inherits(fit, "dglmstarma")) prediction <- prediction$mean
        expect_equal(prediction, expected)
        expect_equal(predict(fit, n.ahead = 3, newobs = empty), predict(fit, n.ahead = 3))
        expect_equal(predict(fit, n.ahead = 0, newobs = empty), predict(fit, n.ahead = 0))
    }
})

test_that("prediction checks the shape and support of new observations", {
    observations <- rbind(c(2, 4, 6, 9), c(3, 5, 8, 10))
    weights <- list(diag(2))
    glm <- glmstarma(observations, wlist = weights, family = vbinomial("logit", size = c(10, 20)))
    dglm <- dglmstarma(observations, wlist = weights, family = vquasipoisson(),
                       control = list(max_fits = 1, print_progress = FALSE))

    for (fit in list(glm, dglm)) {
        invalid <- list(c(1, 2), matrix("1", 2), matrix(1), matrix(1, 2, 2),
                        matrix(c(1, Inf), 2), matrix(c(1, NA_real_), 2),
                        matrix(c(1, NaN), 2), matrix(c(1, -2), 2), matrix(c(1, 2.5), 2))
        for (newobs in invalid) {
            expect_error(predict(fit, newobs = newobs), "newobs")
        }
    }
    expect_error(predict(glm, newobs = matrix(c(11, 1), 2)), "newobs")
})

test_that("prediction matches complete positional lists and named covariate subsets", {
    observations <- rbind(c(2, 4, 6, 9), c(3, 5, 8, 10))
    trend <- rbind(c(0, 1, 2, 3), c(0.5, 1.5, 2.5, 3.5))
    season <- rbind(c(1, 0, 0.5, 2), c(0.2, 1.5, 1.1, 0.8))
    fit <- glmstarma(observations, wlist = list(diag(2)), family = vpoisson(),
                    covariates = list(trend = trend, season = season))
    future <- list(trend = matrix(c(4, 4.5, 5, 5.5), 2),
                   season = matrix(c(0.3, 0.4, 0.5, 0.7), 2))
    coefficients <- coef(fit)
    expected <- coefficients[1] + coefficients[2] * future$trend + coefficients[3] * future$season

    expect_equal(predict(fit, n.ahead = 2, type = "link", newxreg = unname(future)), expected)
    expect_warning(subset <- predict(fit, n.ahead = 2, type = "link", newxreg = future["season"]),
                   "Covariate trend was not found")
    expect_equal(subset, coefficients[1] + coefficients[2] * trend[, c(4, 4)] +
                 coefficients[3] * future$season)

    short <- future
    short$season <- short$season[, 1, drop = FALSE]
    expect_warning(prediction <- predict(fit, n.ahead = 2, type = "link", newxreg = short),
                   "Last value will be repeated")
    expect_equal(prediction, coefficients[1] + coefficients[2] * future$trend +
                 coefficients[3] * future$season[, c(1, 1)])

    names(fit$covariates) <- c("shared", "shared")
    expect_error(predict(fit, newxreg = list(shared = future$trend)), "ambiguous")
    expect_equal(predict(fit, n.ahead = 2, type = "link", newxreg = unname(future)), expected)
})

test_that("prediction rejects invalid new covariates before calling C++", {
    observations <- rbind(c(2, 4, 6, 9), c(3, 5, 8, 10))
    trend <- rbind(c(0, 1, 2, 3), c(0.5, 1.5, 2.5, 3.5))
    season <- SpatialConstant(c(0.2, 1.5, 1.1, 0.8))
    weights <- list(diag(2))
    fit <- glmstarma(observations, wlist = weights, family = vpoisson(),
                    covariates = list(trend = trend, season = season))
    future <- matrix(c(4, 4.5), 2)
    invalid <- list(list(future), list(unknown = future), list(trend = future, trend = future),
                    setNames(list(future), ""), setNames(list(future), NA_character_),
                    list(trend = matrix(1, 3)), list(trend = matrix("1", 2)),
                    list(trend = matrix(c(1, Inf), 2)), list(trend = matrix(numeric(0), 2, 0)),
                    list(trend = SpatialConstant(c(1, 2))))
    for (newxreg in invalid) {
        expect_error(predict(fit, newxreg = newxreg), "newxreg")
    }

    dglm <- dglmstarma(observations, wlist = weights, family = vquasipoisson(),
                       covariates_mean = list(trend = trend),
                       covariates_dispersion = list(season = season),
                       control = list(max_fits = 1, print_progress = FALSE))
    expect_error(predict(dglm, newxreg_mean = list(unknown = future)), "newxreg_mean")
    expect_error(predict(dglm, newxreg_dispersion = list(season = future)), "newxreg_dispersion")
})

testthat::skip_on_cran()
test_that("predict works for glmstarma objects", {
    dat <- chickenpox_test_data()
    chickenpox <- dat$chickenpox
    population_hungary <- dat$population_hungary
    W_hungary <- dat$W_hungary
    covariates <- list(population = population_hungary, 
                       season_cos = SpatialConstant(cos(2 * pi / 52 * 1:522)),
                       season_sin = SpatialConstant(sin(2 * pi / 52 * 1:522)))
    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                        family = vpoisson("log"))
    # test predict function
    predictions <- predict(result, n.ahead = 10)
    expect_is(predictions, "matrix")
    expect_equal(ncol(predictions), 10)
    expect_equal(nrow(predictions), nrow(chickenpox))

    # inhomogeneous intercept
    result <- glmstarma(chickenpox, list(intercept = "inhomogeneous", past_obs = 1), wlist = W_hungary, 
                        family = vpoisson("log"))
    # test predict function
    predictions <- predict(result, n.ahead = 10)
    expect_is(predictions, "matrix")
    expect_equal(ncol(predictions), 10)
    expect_equal(nrow(predictions), nrow(chickenpox))

    # different copulas
    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                        family = vpoisson("log", copula = "frank", copula_param = 2))
    predictions <- predict(result, type = "sample")
    expect_is(predictions, "matrix")

    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                        family = vpoisson("log", copula = "normal", copula_param = 0.5))
    predictions <- predict(result)
    expect_is(predictions, "matrix")

    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                        family = vpoisson("log"))
    # test predict function
    predictions <- predict(result, n.ahead = 10, type = "response")
    expect_is(predictions, "matrix")

    predictions <- predict(result, n.ahead = 10, type = "link")
    expect_is(predictions, "matrix")

    predictions <- predict(result, n.ahead = 10, type = "sample")
    expect_is(predictions, "matrix")
    expect_true(all(predictions >= 0))
    expect_true(all(predictions == round(predictions)))

    # with copula
    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                        family = vpoisson("log", copula = "frank", copula_param = 2))
    expect_is(predictions, "matrix")
    expect_true(all(predictions >= 0))
    expect_true(all(predictions == round(predictions)))

    # With covariates, new observations, new covariate values
    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                        covariates = covariates,
                        family = vpoisson("log"))
    expect_warning(predictions <- predict(result, n.ahead = 10, type = "response"))

    predictions <- predict(result, n.ahead = 10, type = "response", newxreg = list(population = population_hungary[, 1:10], 
                                                season_cos = SpatialConstant(cos(2 * pi / 52 * 523:532)),
                                                season_sin = SpatialConstant(sin(2 * pi / 52 * 523:532))))


    # too few new covariate values
    expect_warning(predictions <- predict(result, n.ahead = 10, type = "response", newxreg = list(population = population_hungary[, 1:5], 
                                                season_cos = SpatialConstant(cos(2 * pi / 52 * 523:532)),
                                                season_sin = SpatialConstant(sin(2 * pi / 52 * 523:525)))))                                            

    set.seed(123)
    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                        covariates = covariates,
                        family = vquasipoisson("log", dispersion = matrix(runif(length(chickenpox), min = 1, max = 10), nrow = nrow(chickenpox), ncol = ncol(chickenpox))))
    expect_error(predict(result, n.ahead = 10, type = "sample", newxreg = list(population = population_hungary[1:10, ], 
                                                season_cos = SpatialConstant(cos(2 * pi / 52 * 523:532)),
                                                season_sin = SpatialConstant(sin(2 * pi / 52 * 523:532)))))


    # new observations provided                                            
    set.seed(123)
    predictions <- predict(result, n.ahead = 10, type = "response", newobs = matrix(rpois(200, 10), nrow = 20, ncol = 10), 
                       newxreg = list(population = population_hungary[, 1:10], 
                                      season_cos = SpatialConstant(cos(2 * pi / 52 * 523:532)),
                                      season_sin = SpatialConstant(sin(2 * pi / 52 * 523:532))))

})






testthat::skip_on_cran()
test_that("predict works for dglmstarma objects", {
    dat <- chickenpox_test_data()
    chickenpox <- dat$chickenpox
    population_hungary <- dat$population_hungary
    W_hungary <- dat$W_hungary
    covariates <- list(population = population_hungary, 
                       season_cos = SpatialConstant(cos(2 * pi / 52 * 1:522)),
                       season_sin = SpatialConstant(sin(2 * pi / 52 * 1:522)))
    result <- dglmstarma(chickenpox, list(past_obs = 1), list(past_obs = 1), wlist = W_hungary, 
                        family = vnegative.binomial("log"),
                        control = list(maxit = 100, print_progress = FALSE))
    # test predict function
    predictions <- predict(result, n.ahead = 10)
    expect_is(predictions, "list")
    expect_equal(length(predictions), 2)
    expect_named(predictions, c("mean", "dispersion"), ignore.order = TRUE)
    expect_is(predictions$mean, "matrix")
    expect_is(predictions$dispersion, "matrix")
    expect_equal(ncol(predictions$mean), 10)
    expect_equal(nrow(predictions$mean), nrow(chickenpox))
    expect_equal(ncol(predictions$dispersion), 10)
    expect_equal(nrow(predictions$dispersion), nrow(chickenpox))

    # inhomogeneous intercept
    result <- dglmstarma(chickenpox, list(intercept = "inhomogeneous", past_obs = 1), list(past_obs = 1), wlist = W_hungary, 
                        family = vnegative.binomial("log"),
                        control = list(maxit = 100, print_progress = FALSE))
    # test predict function
    predictions <- predict(result, n.ahead = 10)
    expect_is(predictions, "list")
    expect_equal(length(predictions), 2)
    expect_named(predictions, c("mean", "dispersion"), ignore.order = TRUE)
    expect_is(predictions$mean, "matrix")
    expect_is(predictions$dispersion, "matrix")
    expect_equal(ncol(predictions$mean), 10)
    expect_equal(nrow(predictions$mean), nrow(chickenpox))
    expect_equal(ncol(predictions$dispersion), 10)
    expect_equal(nrow(predictions$dispersion), nrow(chickenpox))

    # different copulas
    result <- dglmstarma(chickenpox, list(past_obs = 1), list(past_obs = 1), wlist = W_hungary, 
                        family = vquasipoisson("log", copula = "frank", copula_param = 2),
                        control = list(maxit = 100, print_progress = FALSE))
    predictions <- predict(result)
    expect_is(predictions, "list")
    expect_equal(length(predictions), 2)
    expect_named(predictions, c("mean", "dispersion"), ignore.order = TRUE)
    expect_is(predictions$mean, "matrix")
    expect_is(predictions$dispersion, "matrix")


    result <- dglmstarma(chickenpox, list(past_obs = 1), list(past_obs = 1), wlist = W_hungary, 
                        family = vquasipoisson("log", copula = "normal", copula_param = 0.5),
                        control = list(maxit = 100, print_progress = FALSE))
    predictions <- predict(result)
    expect_is(predictions, "list")
    expect_equal(length(predictions), 2)
    expect_named(predictions, c("mean", "dispersion"), ignore.order = TRUE)
    expect_is(predictions$mean, "matrix")
    expect_is(predictions$dispersion, "matrix")

    result <- dglmstarma(chickenpox, list(past_obs = 1), list(past_obs = 1), wlist = W_hungary, 
                        family = vquasipoisson("log"),
                        control = list(maxit = 100, print_progress = FALSE))
    # test predict function
    predictions <- predict(result, n.ahead = 10, type = "response")
    expect_is(predictions, "list")
    expect_equal(length(predictions), 2)
    expect_named(predictions, c("mean", "dispersion"), ignore.order = TRUE)
    expect_is(predictions$mean, "matrix")
    expect_is(predictions$dispersion, "matrix")

    predictions <- predict(result, n.ahead = 10, type = "link")
    expect_is(predictions, "list")
    expect_equal(length(predictions), 2)
    expect_named(predictions, c("mean", "dispersion"), ignore.order = TRUE)
    expect_is(predictions$mean, "matrix")
    expect_is(predictions$dispersion, "matrix")

    set.seed(42)
    predictions <- predict(result, n.ahead = 10, type = "sample")
    expect_is(predictions, "list")
    expect_true(all(predictions$mean >= 0))
    expect_true(all(predictions$mean == round(predictions$mean)))

    result <- dglmstarma(chickenpox, list(past_obs = 1), list(past_obs = 1), wlist = W_hungary, 
                        family = vquasipoisson("log", copula = "frank", copula_param = 2),
                        control = list(maxit = 100, print_progress = FALSE))
    predictions <- predict(result, n.ahead = 10, type = "sample")
    expect_is(predictions, "list")
    expect_true(all(predictions$mean >= 0))
    expect_true(all(predictions$mean == round(predictions$mean)))                    

    # With covariates, new observations, new covariate values

    result <- dglmstarma(chickenpox, list(past_obs = 1), list(past_obs = 1), wlist = W_hungary, 
                        covariates_mean = covariates, covariates_dispersion = covariates,
                        family = vquasipoisson("log"),
                        control = list(maxit = 100, print_progress = FALSE))

    # warning because new covariates are not provided
    expect_warning(predictions <- predict(result, n.ahead = 10, type = "response"))

    # with new covariate values 
    predictions <- predict(result, n.ahead = 10, type = "response", 
                            newxreg_mean = list(population = population_hungary[, 1:10], 
                                                season_cos = SpatialConstant(cos(2 * pi / 52 * 523:532)),
                                                season_sin = SpatialConstant(sin(2 * pi / 52 * 523:532))),
                            newxreg_dispersion = list(population = population_hungary[, 1:10],
                                                season_cos = SpatialConstant(cos(2 * pi / 52 * 523:532)),
                                                season_sin = SpatialConstant(sin(2 * pi / 52 * 523:532))))
    expect_is(predictions, "list")
    expect_equal(length(predictions), 2)
    expect_named(predictions, c("mean", "dispersion"), ignore.order = TRUE)

    # with new observations
    set.seed(123)
    predictions <- predict(result, n.ahead = 10, type = "response", newobs = matrix(rpois(200, 10), nrow = 20, ncol = 10),
                            newxreg_mean = list(population = population_hungary[, 1:10], 
                                                season_cos = SpatialConstant(cos(2 * pi / 52 * 523:532)),
                                                season_sin = SpatialConstant(sin(2 * pi / 52 * 523:532))),
                            newxreg_dispersion = list(population = population_hungary[, 1:10],
                                                season_cos = SpatialConstant(cos(2 * pi / 52 * 523:532)),
                                                season_sin = SpatialConstant(sin(2 * pi / 52 * 523:532))))
    expect_is(predictions, "list")
    expect_equal(length(predictions), 2)
    expect_named(predictions, c("mean", "dispersion"), ignore.order = TRUE)

})














