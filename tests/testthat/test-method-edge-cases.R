test_that("an empty forecast covariate list is accepted for a model without covariates", {
    fit <- glmstarma(matrix(1:12, nrow = 2L), wlist = list(diag(2)), family = vpoisson())

    expect_equal(predict(fit, newxreg = list()), predict(fit))
    expect_error(predict(fit, newxreg = 1), "newxreg.*must be a list")
})

test_that("standard summaries handle feedback and location-specific intercepts", {
    ts <- rbind(c(3, 4, 2, 5, 6, 3, 5, 2, 4, 5),
                c(4, 3, 6, 6, 4, 3, 7, 5, 4, 7))
    fit <- glmstarma(ts, list(intercept = "inhomogeneous", past_obs = 0, past_mean = 0),
                      wlist = list(diag(2)), family = vnormal(dispersion = 1),
                      parameter_init = list(intercept = c(1, 2), past_obs = 0.25, past_mean = 0.15),
                      maxit = 1L)

    coefficients <- summary(fit)$coefficients
    expect_equal(unname(coefficients[["Estimate"]][1:2]), drop(coef(fit, asList = TRUE)$intercept))
    expect_equal(nrow(coefficients), length(coef(fit)))
})

test_that("residuals pad missing initial dispersion after dropping the mean lag", {
    ts <- rbind(c(2, 4, 3, 1, 5, 6, 3, 2), c(5, 2, 4, 3, 7, 4, 6, 2))
    fit <- dglmstarma(ts, model_mean = list(past_obs = 0), wlist = list(diag(2)),
                      family = vquasipoisson(), drop_max_mean_lag = TRUE,
                      max_fits = 1L, print_progress = FALSE, use_fast_if_const_dispersion = TRUE)
    means <- fitted(fit, drop_init = FALSE)
    dispersion <- cbind(1, fit$dispersion$dispersion_matrix)
    expect_equal(ncol(dispersion), ncol(ts))
    expect_equal(residuals(fit, type = "pearson", drop_init = FALSE, ignore_dispersion = FALSE),
                 (ts - means) / sqrt(means * dispersion))
    expect_error(logLik(fit, adjust = NA), "'adjust' must be TRUE or FALSE.", fixed = TRUE)

    fit$mean$n_obs_effective <- 0L
    expect_error(vcov(fit, "dispersion"), "requires positive residual degrees of freedom")
})

test_that("printing an object with no coefficients identifies the empty components", {
    glm <- structure(list(call = quote(glmstarma())), class = "glmstarma")
    dglm <- structure(list(call = quote(dglmstarma())), class = "dglmstarma")
    glm_sim <- structure(list(observations = matrix(1, 2, 3)), class = "glmstarma_sim")
    dglm_sim <- structure(list(observations = matrix(1, 2, 3)), class = "dglmstarma_sim")

    expect_output(print(glm), "No coefficients")
    expect_output(print(dglm), "No mean coefficients.*No dispersion coefficients")
    expect_output(print(glm_sim), "No coefficients")
    expect_output(print(dglm_sim), "No mean coefficients.*No dispersion coefficients")
})

test_that("simulation accessors expand dispersion by location and preserve matrices", {
    withr::local_seed(217)
    dispersion <- c(0.5, 2)
    sim <- glmstarma.sim(4L, list(intercept = 0), list(intercept = "homogeneous"),
                         family = vnormal(dispersion = dispersion), wlist = list(diag(2)),
                         n_start = 1L)
    expect_equal(get_dispersion_values(sim), matrix(dispersion, 2, 4))

    dispersion_matrix <- matrix(c(1, 2, 3, 4, 4, 3, 2, 1), 2, 4)
    sim$family$dispersion <- dispersion_matrix
    expect_identical(get_dispersion_values(sim), dispersion_matrix)
})

test_that("the DGLM simulation summary can omit an unavailable series", {
    withr::local_seed(217)
    model <- list(intercept = "homogeneous")
    sim <- dglmstarma.sim(5L, list(intercept = 1), list(intercept = 0.1), model, model,
                          family = vquasipoisson(), wlist = list(diag(2)), n_start = 1L)
    result <- summary(sim)
    result$pseudo_observations <- NULL

    output <- capture.output(print(result))
    expect_true(any(grepl("Dispersion values", output, fixed = TRUE)))
    expect_false(any(grepl("Pseudo-observations", output, fixed = TRUE)))
})
