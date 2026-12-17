test_that("dispersion-only rounds count toward the DGLM iteration limit", {
    ts <- rbind(c(3, 4, 5, 5, 3, 5, 3, 4), c(8, 2, 2, 1, 1, 15, 1, 1))
    fit <- function(limit, progress = FALSE) {
        dglmstarma(ts, model_dispersion = list(intercept = "inhomogeneous"),
                   family = vquasipoisson(), wlist = list(diag(2)),
                   max_fits = limit, convergence_threshold = 0.012, maxit = 4,
                   previous_param_as_start = TRUE, use_backtracking = FALSE,
                   print_progress = progress)
    }
    short <- fit(1)
    progress <- capture.output(result <- fit(2, progress = TRUE))
    info <- result$convergence_info
    expect_equal(short$convergence_info$outer_iterations, 1)
    expect_equal(info$outer_iterations, 2)
    expect_equal(sub("^Dispersion fit ([0-9]+).*", "\\1", grep("^Dispersion fit ", progress, value = TRUE)),
                 c("0", "1", "2"))
    expect_equal(result$dispersion$param_history[, 1:2, drop = FALSE],
                 short$dispersion$param_history)
    expect_true(info$fncount$dispersion[3] > 0)
    expect_equal(info$fncount$mean[3], 0)
    expect_equal(info$grcount$mean[3], 0)
    expect_equal(info$hecount$mean[3], 0)
    expect_true(all(is.na(info$start$mean[, 3])))
    expect_equal(result$mean$param_history[, 3], result$mean$param_history[, 2])
    expect_equal(result$mean$log_likelihood_history[3], result$mean$log_likelihood_history[2])
    expect_equal(as.numeric(logLik(result, adjust = FALSE)), result$total_log_likelihood_history[3])
})

test_that("a reused optimized dispersion fit retains its parameters and history", {
    ts <- rbind(c(4, 4, 5, 5, 4, 4, 4, 4), c(0, 15, 2, 8, 0, 2, 15, 4))
    fit <- dglmstarma(ts, wlist = list(diag(2)), family = vquasipoisson(),
                      control = list(max_fits = 2, convergence_threshold = 1e-5, maxit = 6,
                                     previous_param_as_start = TRUE, use_backtracking = FALSE,
                                     print_progress = FALSE, parameter_init = list(intercept = 0),
                                     parameter_init_dispersion = list(intercept = 0),
                                     lower_dispersion = 1, upper_dispersion = 1 + 1e-7))
    info <- fit$convergence_info
    expect_equal(info$outer_iterations, 2)
    expect_true(info$fncount$mean[3] > 0)
    expect_equal(info$fncount$dispersion[3], 0)
    expect_true(all(is.na(info$start$dispersion[, 3])))
    expect_equal(fit$dispersion$param_history[, 3], fit$dispersion$param_history[, 2])
    expect_equal(fit$dispersion$log_likelihood_history[3], fit$dispersion$log_likelihood_history[2])
})
