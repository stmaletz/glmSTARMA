test_that("DGLM simulation summaries and their print methods are registered", {
    expect_true(is.function(utils::getS3method("summary", "dglmstarma_sim",
                                              optional = TRUE, envir = baseenv())))
    expect_true(is.function(utils::getS3method("print", "summary.dglmstarma_sim",
                                              optional = TRUE, envir = baseenv())))
})

test_that("summary reports and prints the statistics of a DGLM simulation", {
    withr::local_seed(42)
    model <- list(intercept = "homogeneous")
    sim <- dglmstarma.sim(5L, list(intercept = 1), list(intercept = 0.1),
                          model, model, family = vquasipoisson(),
                          wlist = list(diag(2)), n_start = 1L)
    result <- summary(sim)

    expect_s3_class(result, "summary.dglmstarma_sim")
    expect_equal(result$timepoints, 5L)
    expect_equal(result$locations, 2L)
    expect_identical(result$mean_family, "quasipoisson")
    expect_identical(result$mean_link, sim$mean_family$link)
    expect_identical(result$dispersion_link, sim$dispersion_family$link)
    for (field in c("observations", "pseudo_observations", "dispersion_values")) {
        values <- as.vector(sim[[field]])
        expect_equal(result[[field]]$mean, mean(values))
        expect_equal(result[[field]]$var, stats::var(values))
        expect_equal(result[[field]]$quantiles, stats::quantile(values))
    }

    output <- capture.output(printed <- withVisible(print(result)))
    expect_identical(printed, list(value = result, visible = FALSE))
    expect_true(all(c("Summary of simulated spatio-temporal DGLM",
                      "Mean family: quasipoisson", "Observed values:",
                      "Pseudo-observations:", "Dispersion values:") %in% output))
})
