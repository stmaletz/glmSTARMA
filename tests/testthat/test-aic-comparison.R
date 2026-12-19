information_criteria_fits <- function() {
    ts <- rbind(c(2, 4, 3, 1, 5, 6, 3, 2, 4, 5),
                c(5, 2, 4, 3, 7, 4, 6, 2, 4, 3))
    wlist <- list(diag(2))
    list(
        glmstarma(ts, model = list(past_obs = 0), wlist = wlist,
                  family = vquasipoisson()),
        dglmstarma(ts, model_mean = list(past_obs = 0),
                   model_dispersion = list(past_obs = 0), wlist = wlist,
                   family = vquasipoisson(),
                   control = list(max_fits = 1, print_progress = FALSE))
    )
}

test_that("logLik supplies metadata on both likelihood scales", {
    fits <- information_criteria_fits()
    for (fit in fits) {
        is_dglm <- inherits(fit, "dglmstarma")
        mean_fit <- if (is_dglm) fit$mean else fit
        n_eff <- mean_fit$n_obs_effective -
            if (is_dglm) fit$dispersion$max_time_lag else 0
        n <- nrow(mean_fit$ts) * n_eff
        df <- length(coef(fit))
        adjusted <- if (is_dglm) fit$total_log_likelihood else fit$log_likelihood
        expect_identical(logLik(fit), logLik(fit, adjust = TRUE))
        expect_equal(AIC(fit), fit$aic)
        expect_equal(BIC(fit), fit$bic)
        expect_equal(summary(fit)$bic, BIC(fit))
        for (adjust in c(TRUE, FALSE)) {
            ll <- logLik(fit, adjust = adjust)
            value <- adjusted * if (adjust) 1 else n_eff / ncol(mean_fit$ts)
            expect_s3_class(ll, "logLik")
            expect_equal(as.numeric(ll), value)
            expect_equal(attr(ll, "df"), df)
            expect_equal(attr(ll, "nobs"), n)
            expect_equal(nobs(ll), n)
            expect_equal(AIC(ll), -2 * value + 2 * df)
            expect_equal(AIC(ll, k = 5), -2 * value + 5 * df)
            expect_equal(BIC(ll), -2 * value + log(n) * df)
            expect_equal(AIC(fit, adjust = adjust), AIC(ll))
            expect_equal(AIC(fit, k = 5, adjust = adjust), AIC(ll, k = 5))
            expect_equal(BIC(fit, adjust = adjust), BIC(ll))
        }
        if (is_dglm) {
            for (part in fit[c("mean", "dispersion")]) {
                expect_equal(part$bic, -2 * part$log_likelihood +
                                 log(nrow(part$ts) * part$n_obs_effective) *
                                 length(part$coefficients))
            }
        }
    }
})

test_that("AIC and BIC compare GLM and DGLM fits", {
    fits <- information_criteria_fits()
    glm_fit <- fits[[1]]
    dglm_fit <- fits[[2]]
    df <- vapply(fits, function(fit) length(coef(fit)), integer(1))
    ll <- vapply(fits, function(fit) as.numeric(logLik(fit)), numeric(1))
    n <- vapply(fits, function(fit) attr(logLik(fit), "nobs"), numeric(1))
    expected_aic <- data.frame(df = df, AIC = -2 * ll + 4 * df,
                               row.names = c("glm_fit", "dglm_fit"))
    expected_bic <- data.frame(df = df, BIC = -2 * ll + log(n) * df,
                               row.names = c("glm_fit", "dglm_fit"))
    expect_warning(actual_aic <- AIC(glm_fit, dglm_fit, k = 4),
                   "same number of observations")
    expect_equal(actual_aic, expected_aic)
    expect_warning(actual_bic <- BIC(glm_fit, dglm_fit),
                   "same number of observations")
    expect_equal(actual_bic, expected_bic)
    expect_warning(reverse <- BIC(dglm_fit, glm_fit), "same number of observations")
    expect_equal(reverse, expected_bic[2:1, ])
    for (adjust in c(TRUE, FALSE)) {
        likelihoods <- lapply(fits, logLik, adjust = adjust)
        values <- vapply(likelihoods, as.numeric, numeric(1))
        expect_warning(aic <- AIC(dglm_fit, glm_fit, k = 5, adjust = adjust),
                       "same number of observations")
        expect_equal(aic$AIC, (-2 * values + 5 * df)[2:1])
        expect_identical(rownames(aic), c("dglm_fit", "glm_fit"))
        expect_warning(bic <- BIC(glm_fit, dglm_fit, adjust = adjust),
                       "same number of observations")
        expect_equal(bic$BIC, -2 * values + log(n) * df)
    }
    expect_identical(rownames(AIC(glm_fit, glm_fit)), c("glm_fit", "glm_fit.1"))
    expect_identical(rownames(BIC(glm_fit, glm_fit)), c("glm_fit", "glm_fit.1"))
    expect_error(AIC(glm_fit, 4), "Supply 'k' and 'adjust' by name")
    expect_error(BIC(glm_fit, adjust = NA), "'adjust' must be")
})
