test_that("feedback reconstructs the fitted link across response families", {
    ts <- rbind(c(2, 4, 3, 5, 6, 3), c(3, 5, 2, 4, 5, 2))
    fit <- glmstarma(ts, list(past_obs = 0, past_mean = 0), list(diag(2)), vpoisson(),
                      parameter_init = list(intercept = 1, past_obs = 0.1, past_mean = 0.2),
                      maxit = 1L)
    means <- c(2, 3)
    sizes <- c(8, 10)
    p <- means / sizes
    scale <- 0.8

    cases <- list(
        poisson_identity = list(vpoisson("identity"), means),
        poisson_log = list(vpoisson("log"), log(means)),
        poisson_sqrt = list(vpoisson("sqrt"), sqrt(means)),
        quasipoisson_identity = list(vquasipoisson("identity"), means),
        quasipoisson_log = list(vquasipoisson("log"), log(means)),
        quasipoisson_sqrt = list(vquasipoisson("sqrt"), sqrt(means)),
        quasipoisson_softplus = list(vquasipoisson("softplus", const = scale), means),
        negative_binomial_identity = list(vnegative.binomial("identity"), means),
        negative_binomial_log = list(vnegative.binomial("log"), log(means)),
        negative_binomial_sqrt = list(vnegative.binomial("sqrt"), sqrt(means)),
        negative_binomial_softplus = list(vnegative.binomial("softplus", const = scale), means),
        binomial_identity = list(vbinomial("identity", size = sizes), p),
        binomial_logit = list(vbinomial("logit", size = sizes), p),
        binomial_probit = list(vbinomial("probit", size = sizes), p),
        quasibinomial_identity = list(vquasibinomial("identity", size = sizes), p),
        quasibinomial_logit = list(vquasibinomial("logit", size = sizes), p),
        quasibinomial_probit = list(vquasibinomial("probit", size = sizes), p),
        quasibinomial_softclipping = list(vquasibinomial("softclipping", size = sizes, const = scale), p),
        gamma_identity = list(vgamma("identity"), means),
        gamma_inverse = list(vgamma("inverse"), 1 / means),
        inverse_gaussian_natural = list(vinverse.gaussian("1/mu^2"), 1 / means^2),
        inverse_gaussian_inverse = list(vinverse.gaussian("inverse"), 1 / means),
        inverse_gaussian_identity = list(vinverse.gaussian("identity"), means),
        inverse_gaussian_log = list(vinverse.gaussian("log"), log(means)),
        normal_identity = list(vnormal("identity"), means),
        normal_log = list(vnormal("log"), log(means)),
        normal_inverse = list(vnormal("inverse"), 1 / means)
    )
    fit$coefficients_list <- list(intercept = 0.5, past_obs = matrix(0), past_mean = matrix(0.25))
    forecast <- function(family, means) {
        fit$family <- family
        fit$fitted.values[,] <- means
        drop(predict(fit, type = "link"))
    }

    expect_equal(lapply(cases, function(case) forecast(case[[1L]], means)),
                 lapply(cases, function(case) 0.5 + 0.25 * case[[2L]]))

    low_mean <- .Machine$double.xmin / 2
    fit$coefficients_list$intercept <- 0
    for (scale in c(1, 1e-310)) {
        tiny <- forecast(vbinomial("softclipping", size = sizes, const = scale), c(low_mean, 0))
        expect_equal(tiny[1L] / low_mean, 0.25 / sizes[1L])
        expect_equal(tiny[2L], 0)
    }
})

test_that("DGLM forecast feedback uses the last fitted mean as well as the last observation", {
    ts <- rbind(c(3, 4, 2, 5, 6, 3, 5, 2, 4, 5),
                c(4, 3, 6, 6, 4, 3, 7, 5, 4, 7))
    fit <- dglmstarma(ts, model_mean = list(past_obs = 0, past_mean = 0),
                      family = vnormal(), wlist = list(diag(2)),
                      parameter_init = list(intercept = 2, past_obs = 0.2, past_mean = 0.3),
                      maxit = 1L, max_fits = 1L, use_backtracking = FALSE,
                      use_fast_if_const_dispersion = TRUE, print_progress = FALSE)
    coefficients <- coef(fit, asList = TRUE)$mean
    expected <- drop(coefficients$intercept) +
        drop(coefficients$past_obs) * ts[, ncol(ts)] +
        drop(coefficients$past_mean) * fit$mean$fitted.values[, ncol(ts)]

    expect_equal(drop(predict(fit)$mean), expected)

    bad_mean <- fit
    bad_mean$mean$fitted.values <- cbind(fit$mean$fitted.values, 1)
    expect_error(predict(bad_mean), "Fitted values and lags must match")
    bad_dispersion <- fit
    bad_dispersion$dispersion$ts <- cbind(ts, 1)
    expect_error(predict(bad_dispersion), "Dispersion history cannot be longer")
})

test_that("negative binomial dispersion feedback validates its saved link history", {
    ts <- rbind(c(2, 5, 4, 1, 3, 6, 5, 2, 3, 4),
                c(3, 5, 7, 4, 2, 3, 4, 8, 4, 2))
    fit <- dglmstarma(ts, model_dispersion = list(past_obs = 0, past_mean = 0),
                      family = vnegative.binomial(), wlist = list(diag(2)),
                      parameter_init_dispersion = list(intercept = -0.6, past_obs = 0.1, past_mean = 0.3),
                      max_fits = 1L, maxit = 1L, use_backtracking = FALSE, print_progress = FALSE)

    fit$dispersion$link_values <- NULL
    expect_error(predict(fit), "requires stored dispersion link values")
    fit$dispersion$link_values <- matrix(0, nrow = 1L, ncol = ncol(ts))
    expect_error(predict(fit), "Stored dispersion link values do not match")
})

test_that("GLM forecasts validate the saved fitted values", {
    ts <- matrix(1:12, nrow = 2L)
    fit <- glmstarma(ts, wlist = list(diag(2)), family = vpoisson())
    fit$fitted.values <- fit$fitted.values[, -1L, drop = FALSE]

    expect_error(predict(fit), "Fitted values and lags must match")
})

test_that("a zero-horizon forecast can be given time-varying covariates", {
    ts <- rbind(c(3, 4, 2, 5, 6, 3, 5, 2), c(4, 3, 6, 6, 4, 3, 7, 5))
    covariates <- list(shared = SpatialConstant(c(1, 2, 1, 3, 2, 5, 4, 0)),
                       local = rbind(c(1, 4, 5, 2, 1, 2, 4, 3), c(0, 3, 5, 4, 3, 1, 4, 5)))
    fit <- glmstarma(ts, wlist = list(diag(2)), covariates = covariates,
                      family = vnormal(dispersion = 1))

    expect_equal(dim(predict(fit, n.ahead = 0L, newxreg = covariates)), c(2L, 0L))
})

test_that("DGLM forecast residuals reject invalid means induced by future covariates", {
    ts <- rbind(c(2, 4, 3, 1, 5, 6, 3, 2), c(5, 2, 4, 3, 7, 4, 6, 2))
    history <- list(x = SpatialConstant(c(1, 2, 1, 3, 2, 5, 4, 0)))
    future <- list(x = SpatialConstant(c(1e6, 1)))

    residual_names <- c(deviance = "deviance", pearson = "Pearson")
    for (type in names(residual_names)) {
        fit <- dglmstarma(ts, family = vquasipoisson(), wlist = list(diag(2)),
                          covariates_mean = history, pseudo_observations = type,
                          parameter_init = list(intercept = 1, covariates = 0.1),
                          maxit = 1L, max_fits = 1L, use_backtracking = FALSE, print_progress = FALSE)

        expect_error(predict(fit, n.ahead = 2L, newobs = matrix(c(1, 2), 2),
                             newxreg_mean = future),
                     paste("Invalid expectations for", residual_names[[type]], "residuals"),
                     fixed = TRUE)
    }
})
