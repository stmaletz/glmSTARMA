test_that("optim handles an overflowing penalty for a finite starting likelihood", {
    ts <- matrix(c(-7e153, 7e153, -7e153, 7e153), nrow = 4L)
    fit <- glmstarma(ts, wlist = list(diag(4)), family = vnormal(dispersion = 1),
                     control = glmstarma.control(method = "optim", maxit = 1L,
                                                 parameter_init = list(intercept = 0)))

    likelihood <- as.numeric(logLik(fit, adjust = FALSE))
    expect_equal(likelihood, sum(dnorm(ts, log = TRUE)))
    expect_gt(-likelihood, .Machine$double.xmax / 2)
})

test_that("optim rejects returned coefficients with inadmissible Poisson means", {
    ts <- matrix(c(1, 4, 2, 3, 5, 6, 2, 4, 8, 1, 3, 6), nrow = 2L)
    starts <- c(log = 8, identity = 0.5)

    for (link in names(starts)) {
        control <- glmstarma.control(method = "optim", fnscale = -1, maxit = 20L,
                                     parameter_init = list(intercept = starts[[link]]))
        expect_error(glmstarma(ts, wlist = list(diag(2)), family = vpoisson(link), control = control),
                     "The fitted parameters give an invalid conditional mean", fixed = TRUE)
    }
})

test_that("native fitting handles an unavailable spatial order in both weight formats", {
    ts <- rbind(c(2, 5, 4, 1, 3, 6, 5, 2, 3, 4),
                c(3, 5, 7, 4, 2, 3, 4, 8, 4, 2))
    weights <- list(diag(2), matrix(c(0, 1, 1, 0), 2))
    fit <- glmstarma(ts, list(past_obs = 1), wlist = weights, family = vnormal(dispersion = 1))

    for (use_sparsity in c(FALSE, TRUE)) {
        expect_error(glmSTARMA:::glmstarma_cpp(
            ts = ts, covariate_list = list(), model = fit$model, wlist_ar = weights[1L],
            wlist_ma = NULL, wlist_covariates = NULL, family = fit$family,
            control = glmstarma.control(use_sparsity = use_sparsity, maxit = 20L)
        ), "information matrix is singular", fixed = TRUE)
    }
})

test_that("underdispersed Poisson inversion resolves a probability just below one", {
    probability <- 1 - .Machine$double.eps / 2
    local_mocked_bindings(
        rCopula = function(n, copula) matrix(probability, nrow = n, ncol = 2L),
        .package = "copula"
    )
    family <- vquasipoisson("identity", dispersion = 0.25, sampling_method = "chop_down",
                            copula = "normal", copula_param = 0.4)
    draws <- glmstarma.sim(2L, list(intercept = 3.75), list(intercept = "homogeneous"),
                           family = family, wlist = list(diag(2)), n_start = 1L)$observations

    expect_equal(draws, matrix(7, 2L, 2L))
})
