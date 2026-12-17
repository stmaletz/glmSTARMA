test_that("DGLM mean backtracking interpolates from the previous accepted fit", {
    ts <- rbind(c(2, 3, 2, 2, 2, 3, 2, 2), c(0, 7, 3, 15, 2, 12, 9, 4))
    fit <- function(backtracking) {
        dglmstarma(ts, model_mean = list(past_obs = 0),
                   model_dispersion = list(intercept = "inhomogeneous"),
                   family = vquasipoisson(), wlist = list(diag(2)),
                   control = list(use_backtracking = backtracking, alpha_start = 0.5,
                                  min_alpha = 0.5, max_fits = 1, convergence_threshold = 0,
                                  previous_param_as_start = FALSE, print_progress = FALSE,
                                  parameter_init = list(intercept = 0, past_obs = 0.1)))
    }
    direct <- fit(FALSE)
    backtracked <- fit(TRUE)
    old_mean <- direct$mean$param_history[, 1]
    proposal <- direct$mean$param_history[, 2]
    first_dispersion <- direct$dispersion$param_history[, 1]
    expected <- 0.5 * old_mean + 0.5 * proposal
    y <- ts[, -1]
    lagged <- ts[, -ncol(ts)]
    likelihood <- function(parameters) {
        means <- exp(parameters[1] + parameters[2] * log1p(lagged))
        saturated <- dpois(y, y, log = TRUE)
        sum(saturated - (saturated - dpois(y, means, log = TRUE)) / exp(first_dispersion) -
                first_dispersion / 2)
    }

    expect_gt(likelihood(expected), likelihood(old_mean))
    expect_lt(likelihood(0.5 * c(0, 0.1) + 0.5 * proposal), likelihood(old_mean))
    expect_equal(backtracked$dispersion$param_history[, 1], first_dispersion)
    expect_equal(backtracked$mean$param_history[, 2], expected)
})

test_that("DGLM dispersion backtracking rejects a lower likelihood at the current mean", {
    ts <- rbind(c(7, 2, 7, 8, 6, 1, 0, 6), c(4, 0, 20, 3, 2, 8, 8, 12))
    fit <- function(backtracking) {
        dglmstarma(ts, model_dispersion = list(intercept = "inhomogeneous"),
                   family = vnegative.binomial(dispersion = 0.4), wlist = list(diag(2)),
                   control = list(use_backtracking = backtracking, alpha_start = 1,
                                  min_alpha = 1, max_fits = 1, convergence_threshold = 0,
                                  print_progress = FALSE, parameter_init = list(intercept = 0)))
    }
    direct <- fit(FALSE)
    backtracked <- fit(TRUE)
    mean <- exp(direct$mean$param_history[1, 2])
    old_dispersion <- direct$dispersion$param_history[, 1]
    proposal <- direct$dispersion$param_history[, 2]
    likelihood <- function(parameters) {
        dispersion <- pmax((exp(parameters) - 1) / mean, 0)
        sum(dnbinom(ts, size = 1 / dispersion, mu = mean, log = TRUE))
    }

    expect_lt(likelihood(proposal), likelihood(old_dispersion))
    expect_equal(backtracked$mean$param_history, direct$mean$param_history)
    expect_equal(backtracked$dispersion$param_history[, 2], old_dispersion)
    expect_equal(as.numeric(logLik(backtracked, adjust = FALSE)), likelihood(old_dispersion))
})
