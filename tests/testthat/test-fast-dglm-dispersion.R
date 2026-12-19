test_that("fast DGLM dispersion uses the fitted window and consistent degrees of freedom", {
    ts <- rbind(c(2, 4, 3, 1, 5, 6, 3, 2, 4, 5),
                c(5, 2, 4, 3, 7, 4, 6, 2, 4, 3),
                c(1, 3, 2, 6, 2, 4, 1, 5, 3, 7))
    sites <- nrow(ts)
    times <- ncol(ts) - 1
    for (intercept in c("homogeneous", "inhomogeneous")) {
        estimates <- list()
        for (drop in c(FALSE, TRUE)) {
            fit <- dglmstarma(ts, model_mean = list(past_obs = 0),
                              model_dispersion = list(intercept = intercept),
                              wlist = list(diag(sites)), family = vquasipoisson(),
                              control = list(use_fast_if_const_dispersion = TRUE,
                                             drop_max_mean_lag = drop, max_fits = 1,
                                             use_backtracking = FALSE, print_progress = FALSE))
            pseudo <- fit$dispersion$ts
            used <- tail(seq_len(ncol(pseudo)), times)
            pooled_df <- sites * times - length(fit$mean$coefficients)
            df <- if (intercept == "homogeneous") pooled_df else pooled_df / sites
            numerator <- if (intercept == "homogeneous") sum(pseudo[, used]) else rowSums(pseudo[, used])
            expected <- numerator / df
            estimates[[length(estimates) + 1L]] <- drop(fit$dispersion$coefficients)
            expect_equal(drop(fit$dispersion$coefficients), expected)
            expect_equal(fit$dispersion$n_obs_effective, times)
            expect_equal(dim(fit$dispersion$dispersion_matrix), dim(pseudo))
            expect_equal(fitted(fit, "dispersion", drop_init = FALSE),
                         matrix(rep(expected, length.out = sites), sites, ncol(pseudo)))
            expect_equal(ncol(fitted(fit, "dispersion")), times)
            expect_equal(diag(vcov(fit, "dispersion")), 2 * expected^2 / df)
            expect_equal(summary(fit)$coefficients_dispersion[["Std. Error"]],
                         sqrt(2 * expected^2 / df))
            expect_equal(fit$algorithm_info$dispersion$method, "moment estimator")
            expect_true(all(is.na(fit$convergence_info$start$dispersion)))
            expect_true(all(fit$convergence_info$fncount$dispersion == 0))
            expect_true(all(fit$convergence_info$convergence$dispersion == 1))
        }
        expect_equal(estimates[[1]], estimates[[2]])
    }
})

test_that("fast negative binomial dispersion uses the mean from the same time point", {
    ts <- rbind(c(2, 5, 3, 8, 2, 6, 3, 4), c(4, 2, 12, 3, 5, 3, 7, 6))
    for (drop in c(FALSE, TRUE)) {
        fit <- dglmstarma(ts, model_mean = list(past_obs = 0),
                          wlist = list(diag(2)), family = vnegative.binomial(dispersion = 0.4),
                          control = list(use_fast_if_const_dispersion = TRUE,
                                         drop_max_mean_lag = drop, max_fits = 1,
                                         use_backtracking = FALSE, print_progress = FALSE))
        pseudo <- fit$dispersion$ts
        means <- fitted(fit, drop_init = FALSE)
        columns <- tail(seq_len(ncol(ts)), ncol(pseudo))
        q <- drop(fit$dispersion$coefficients)
        expected <- (q - 1) / means[, columns, drop = FALSE]
        expected[expected < 0] <- 0
        expect_equal(fit$dispersion$dispersion_matrix, expected)
        expect_equal(fitted(fit, "dispersion", drop_init = FALSE), expected)
    }
})

test_that("an optimized constant dispersion model reports its optimizer", {
    ts <- rbind(c(2, 4, 3, 1, 5, 6, 3, 2), c(5, 2, 4, 3, 7, 4, 6, 2))
    fit <- dglmstarma(ts, wlist = list(diag(2)), family = vquasipoisson(),
                      control = list(use_fast_if_const_dispersion = FALSE,
                                     max_fits = 1, print_progress = FALSE))
    expect_equal(fit$algorithm_info$dispersion$method, "nloptr")
    expect_true(any(fit$convergence_info$fncount$dispersion > 0))
    expect_true(all(is.finite(fit$convergence_info$start$dispersion)))
})
