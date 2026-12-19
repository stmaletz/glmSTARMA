test_that("GLM fitting distinguishes insufficient observations from zero residual degrees of freedom", {
    wlist <- list(diag(2))
    ts <- matrix(c(2, 4), 2)
    model <- list(intercept = "inhomogeneous")
    expect_error(glmstarma(ts, model, wlist, vnormal()),
                 "GLM.*positive residual degrees of freedom.*2 observations.*2 coefficients")

    fixed <- glmstarma(ts, model, wlist, vnormal(dispersion = 1))
    expect_equal(unname(coef(fixed)), c(2, 4))
    expect_equal(fitted(fixed), ts)
    expect_true(all(is.finite(vcov(fixed))))

    expect_error(glmstarma(ts, model, wlist, vnormal(dispersion = 1),
                           covariates = list(x = matrix(c(1, 2), 2))),
                 "GLM.*too few effective observations.*2 observations.*3 coefficients")
})

test_that("DGLM fitting checks each effective sample size and fast dispersion degrees of freedom", {
    expect_error(dglmstarma(matrix(c(2, 4), 2), model_mean = list(intercept = "inhomogeneous"),
                            wlist = list(diag(2)), family = vquasipoisson(),
                            control = list(use_fast_if_const_dispersion = TRUE)),
                 "fast DGLM dispersion.*positive residual degrees of freedom")

    expect_error(dglmstarma(matrix(1:3, 1), model_dispersion = list(past_obs = 0),
                            covariates_dispersion = list(x = SpatialConstant(c(0, 1, 2))),
                            wlist = list(diag(1)), family = vquasipoisson()),
                 "DGLM dispersion model.*too few effective observations.*2 observations.*3 coefficients")

    expect_error(dglmstarma(matrix(1:7, 1), model_mean = list(past_obs = c(0, 0)),
                            model_dispersion = list(past_obs = 0, past_obs_time_lags = 3),
                            wlist = list(diag(1)), family = vquasipoisson()),
                 "DGLM mean refit.*too few effective observations.*2 observations.*3 coefficients")
})

test_that("singular and non-finite information matrices identify the model part", {
    ts <- matrix(c(2, 5, 4, 1, 3, 6, 5, 2, 3, 4,
                   3, 5, 7, 4, 2, 3, 4, 8, 4, 2), nrow = 2)
    wlist <- list(diag(2))
    trend <- SpatialConstant(seq_len(ncol(ts)) / ncol(ts))
    duplicate <- list(first = trend, second = trend)
    control <- list(max_fits = 1, print_progress = FALSE, use_backtracking = FALSE)
    expect_error(glmstarma(ts, wlist = wlist, family = vpoisson(), covariates = duplicate),
                 "GLM.*information matrix.*singular")
    expect_error(dglmstarma(ts, wlist = wlist, family = vquasipoisson(),
                            covariates_mean = duplicate, control = control),
                 "DGLM mean model.*information matrix.*singular")
    expect_error(dglmstarma(ts, wlist = wlist, family = vquasipoisson(),
                            covariates_dispersion = duplicate, control = control),
                 "DGLM dispersion model.*information matrix.*singular")

    expect_error(glmstarma(matrix(1, 2, 2), wlist = wlist,
                           family = vnormal(dispersion = 1e-320),
                           control = list(maxit = 1L)),
                 "GLM.*information matrix.*non-finite")
})
