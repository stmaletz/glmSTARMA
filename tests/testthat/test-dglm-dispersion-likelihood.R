test_that("DGLM dispersion histories report the Gamma log-likelihood", {
    ts <- rbind(c(2, 5, 3, 8, 2, 6, 3, 4), c(4, 2, 12, 3, 5, 3, 7, 6))
    for (family in list(vquasipoisson(), vnegative.binomial(dispersion = 0.4))) {
        for (fast in c(FALSE, TRUE)) {
            fit <- dglmstarma(ts, model_mean = list(past_obs = 0),
                              family = family, wlist = list(diag(2)),
                              control = list(use_fast_if_const_dispersion = fast,
                                             drop_max_mean_lag = FALSE, max_fits = 1,
                                             use_backtracking = FALSE, print_progress = FALSE))
            dispersion <- fit$dispersion
            used <- tail(seq_len(ncol(dispersion$ts)), dispersion$n_obs_effective)
            pseudo <- dispersion$ts[, used, drop = FALSE]
            q <- if (fast) {
                drop(dispersion$coefficients)
            } else {
                links <- dispersion$link_values
                exp(links[, tail(seq_len(ncol(links)), dispersion$n_obs_effective), drop = FALSE])
            }
            expect_equal(tail(dispersion$log_likelihood_history, 1),
                         sum(dgamma(pseudo, shape = 1 / 2, scale = 2 * q, log = TRUE)))
        }
    }
})

test_that("zero pseudo-observations can yield an infinite Gamma log-likelihood", {
    ts <- rbind(c(1, 2, 3, 2, 1, 3, 2, 2), c(3, 2, 1, 2, 3, 1, 2, 2))
    progress <- capture.output(
        fit <- dglmstarma(ts, family = vnormal(), wlist = list(diag(2)),
                          control = list(use_fast_if_const_dispersion = TRUE, max_fits = 1,
                                         lower_dispersion = 0, parameter_init = list(intercept = 2),
                                         print_progress = TRUE))
    )
    expect_true(any(fit$dispersion$ts == 0))
    expect_equal(fit$dispersion$log_likelihood_history, c(Inf, Inf))
    expect_match(tolower(grep("^Dispersion fit 1 ", progress, value = TRUE)),
                 "rel. change in ll: inf$")
})
