test_that("printing simulations uses the registered GLM and DGLM methods", {
    withr::local_seed(42)
    weights <- list(diag(2))
    model <- list(intercept = "homogeneous", past_obs = 0)
    parameters <- list(intercept = 1, past_obs = matrix(0.1))
    glm <- glmstarma.sim(4L, parameters, model, family = vpoisson(),
                         wlist = weights, n_start = 1L)
    dglm <- dglmstarma.sim(4L, parameters, list(intercept = 0.1),
                           model, list(intercept = "homogeneous"),
                           family = vquasipoisson(), wlist = weights, n_start = 1L)

    for (sim in list(glm, dglm)) {
        is_double <- inherits(sim, "dglmstarma_sim")
        class_name <- class(sim)[1L]
        expect_true(is.function(utils::getS3method("print", class_name, optional = TRUE,
                                                  envir = baseenv())))

        output <- capture.output(printed <- withVisible(print(sim)))
        heading <- if (is_double) "Simulated spatio-temporal DGLM" else "Simulated spatio-temporal GLM"
        expect_identical(output[1L], heading)
        expect_true("Time-points: 4 | Locations: 2" %in% output)
        expect_true("Autoregressive Coefficients:" %in% output)
        expect_identical(printed, list(value = sim, visible = FALSE))
        if (is_double) {
            expect_true(any(grepl("True Coefficients - Mean Model", output, fixed = TRUE)))
            expect_true(any(grepl("True Coefficients - Dispersion Model", output, fixed = TRUE)))
        } else {
            expect_true("True Coefficients" %in% trimws(output))
        }
    }
})
