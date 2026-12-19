test_that("an automatic inverse link start is replaced when reciprocal observations average to zero", {
    ts <- rbind(c(1, -1, 2, -2), c(2, -2, 1, -1))
    fit <- glmstarma(ts, wlist = list(diag(2)), family = vnormal("inverse", dispersion = 1),
                      maxit = 1L)

    expect_equal(fitted(fit), matrix(1, 2, 4))
    expect_true(is.finite(logLik(fit)))
})

test_that("a finite starting mean can still give a non-finite log-likelihood", {
    ts <- matrix(1:8, nrow = 2L)

    expect_error(glmstarma(ts, wlist = list(diag(2)), family = vnormal(dispersion = 1),
                           parameter_init = list(intercept = 1e308)),
                 "Starting parameters give a non-finite log-likelihood")
})

test_that("DGLM progress warns when the optimizer budget and backtracking stall a fit", {
    ts <- rbind(c(7, 2, 7, 8, 6, 1, 0, 6), c(4, 0, 20, 3, 2, 8, 8, 12))
    warnings <- character()
    fit <- function(maxit) {
        invisible(capture.output(withCallingHandlers(
            dglmstarma(ts, model_dispersion = list(intercept = "inhomogeneous"),
                       family = vnegative.binomial(dispersion = 0.4), wlist = list(diag(2)),
                       maxit = maxit, max_fits = 1L, convergence_threshold = 0,
                       alpha_start = 1, min_alpha = 1, parameter_init = list(intercept = 0),
                       print_progress = TRUE, print_warnings = TRUE),
            warning = function(condition) {
                warnings <<- c(warnings, conditionMessage(condition))
                invokeRestart("muffleWarning")
            }
        )))
    }

    fit(1L)
    fit(4L)
    expect_true(any(grepl("No improvement found", warnings, fixed = TRUE)))
    expect_true(any(grepl("There were convergence issues", warnings, fixed = TRUE)))
    expect_true(any(grepl("Model did not converge after 1 iterations", warnings, fixed = TRUE)))
})

test_that("negative binomial moment estimates are converted again when the mean is refitted", {
    ts <- rbind(c(7, 2, 7, 8, 6, 1, 0, 6), c(4, 0, 20, 3, 2, 8, 8, 12))
    fit <- dglmstarma(ts, model_mean = list(past_obs = 0), wlist = list(diag(2)),
                      family = vnegative.binomial(dispersion = 0.4),
                      max_fits = 3L, convergence_threshold = 1e-8, maxit = 6L,
                      use_backtracking = FALSE, print_progress = FALSE,
                      parameter_init = list(intercept = 1, past_obs = 0.1),
                      use_fast_if_const_dispersion = TRUE,
                      lower_dispersion = 2, upper_dispersion = 2 + 1e-12)

    expect_gte(fit$convergence_info$outer_iterations, 2L)
    estimate <- drop(coef(fit, asList = TRUE)$dispersion$intercept)
    expect_equal(drop(fit$dispersion$param_history), rep(estimate, ncol(fit$dispersion$param_history)))

    means <- fitted(fit)
    dispersion <- fitted(fit, "dispersion")
    expect_equal(dispersion, (estimate - 1) / means)
    expect_equal(as.numeric(logLik(fit, adjust = FALSE)),
                 sum(dnbinom(ts[, -1L], mu = means, size = 1 / dispersion, log = TRUE)))
})

test_that("a softclipping fit retains nonzero information near exponential underflow", {
    ts <- matrix(0, 2, 4)
    size <- 1e8
    fit <- glmstarma(ts, wlist = list(diag(2)), family = vbinomial("softclipping", size = size),
                      parameter_init = list(intercept = -711), maxit = 1L)
    expected <- exp(-711 + log(-expm1(-1)) + log(size) + log(length(ts)))

    expect_equal(drop(fit$information) / expected, 1)
})
