test_that("Fisher scaling is an optional fitting control", {
    expect_false("fisher_scaling" %in% names(formals(glmstarma)))
    expect_false("fisher_scaling" %in% names(formals(dglmstarma)))
    expect_identical(glmstarma.control()$fisher_scaling, FALSE)
    expect_identical(dglmstarma.control()$fisher_scaling, FALSE)
    expect_error(glmstarma.control(fisher_scaling = 1), "fisher_scaling")
    expect_error(dglmstarma.control(fisher_scaling = NA), "fisher_scaling")
})

test_that("Fisher scaling gives BFGS the least-squares step for a Gaussian model", {
    x <- matrix(100 * seq_len(12), nrow = 2)
    z <- matrix(rep(c(0, 0.01, 0.02), 4), nrow = 2)
    errors <- matrix(c(1, 0, -0.5, 0.2, 0.4, -1, 0.6, 0.3, -0.7, 0.8, -0.2, 0.1), nrow = 2)
    ts <- 2 + 0.004 * x - 30 * z + errors
    fit <- function(...) {
        glmstarma(ts, wlist = list(diag(2)), family = vnormal(dispersion = 1),
                   covariates = list(x = x, z = z), ...)
    }
    control <- glmstarma.control(method = "optim", maxit = 1L, fnscale = 3,
                                 parameter_init = list(intercept = 1, covariates = c(0, 0)),
                                 fisher_scaling = TRUE)
    scaled <- fit(control = control)
    from_dots <- do.call(fit, control)
    control$fisher_scaling <- FALSE
    unscaled <- fit(control = control)

    least_squares <- lm.fit(cbind(1, c(x), c(z)), c(ts))$coefficients
    expect_equal(coef(scaled), unname(least_squares))
    expect_identical(coef(from_dots), coef(scaled))
    expect_equal(drop(scaled$convergence$start), c(1, 0, 0))
    expect_equal(scaled$convergence$hecount, 1)
    expect_gt(as.numeric(logLik(scaled, adjust = FALSE)), as.numeric(logLik(unscaled, adjust = FALSE)))
})

test_that("Fisher scaling preserves the non-negative L-BFGS-B bounds", {
    x <- matrix(rep(c(0, 1000), each = 6), nrow = 2)
    ts <- matrix(c(5, 6, 8, 7, 5, 7, 2, 1, 3, 2, 1, 3), nrow = 2)
    fit <- glmstarma(ts, wlist = list(diag(2)), family = vpoisson("identity"),
                     covariates = list(x = x),
                     control = glmstarma.control(method = "optim", fisher_scaling = TRUE,
                                                 parameter_init = list(intercept = 4, covariates = 0.001),
                                                 factr = 1e4))

    # Counts decrease with x, so the constrained optimum has a zero slope.
    expect_equal(coef(fit), c(mean(ts), 0), tolerance = 1e-6)
    expect_true(fit$convergence$convergence)
    expect_equal(fit$convergence$hecount, 1)
})

test_that("Fisher scaling uses unit scales when initial information has a zero diagonal entry", {
    ts <- rbind(c(1, 4, 1, 6, 2, 7, 5, 4), c(5, 2, 6, 4, 8, 2, 3, 6))
    x <- matrix(seq(-1, 1, length.out = length(ts)), nrow = nrow(ts))
    fit <- function(scaling) {
        glmstarma(ts, model = list(past_obs = 0, past_mean = 0), wlist = list(diag(2)),
                  family = vnormal(dispersion = 1), covariates = list(x = x),
                  control = glmstarma.control(method = "optim", fisher_scaling = scaling,
                                              init_link = "zero", parameter_init = list(
                                                  intercept = 0, past_obs = 0, past_mean = 0, covariates = 0)))
    }

    # Zero starting predictors give the feedback coefficient zero information.
    scaled <- fit(TRUE)
    expect_identical(coef(scaled), coef(fit(FALSE)))
    expect_equal(scaled$convergence$hecount, 1)
})

test_that("DGLM recalculates Fisher scaling for the mean and dispersion fits", {
    ts <- rbind(c(1, 4, 1, 6, 2, 7, 5, 4), c(5, 2, 6, 4, 8, 2, 3, 6))
    fit <- dglmstarma(ts, wlist = list(diag(2)), family = vnormal(),
                      control = dglmstarma.control(method = "optim", fisher_scaling = TRUE,
                                                   print_progress = FALSE, max_fits = 3L,
                                                   convergence_threshold = 0, reltol = 1e-10))

    expect_equal(unname(coef(fit)[1L]), mean(ts))
    expect_equal(c(fitted(fit, "dispersion")), rep(mean((ts - mean(ts))^2), length(ts)), tolerance = 1e-6)
    expect_gt(sum(fit$convergence_info$hecount$mean), 1)
    expect_gt(sum(fit$convergence_info$hecount$dispersion), 1)
})
