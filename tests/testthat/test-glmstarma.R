# glmstarma:

test_that("models without feedback return the fitted means", {
    observations <- matrix(c(2, 5, 4, 1, 3, 6, 5, 2, 3, 4,
                             3, 5, 7, 4, 2, 3, 4, 8, 4, 2), nrow = 2)
    weights <- list(diag(nrow(observations)))

    fit <- glmstarma(observations, wlist = weights, family = vpoisson())
    expected <- matrix(mean(observations), nrow(observations), ncol(observations))
    expect_equal(fitted(fit), expected, tolerance = 1e-6)

    ar_fit <- glmstarma(observations, model = list(past_obs = 0),
                      wlist = weights, family = vpoisson())
    ar_link <- matrix(ar_fit$design_matrix %*% coef(ar_fit), nrow(observations))
    expect_equal(ar_fit$link_values[, -1, drop = FALSE], ar_link)
    expect_equal(fitted(ar_fit), exp(ar_link))

    double_fit <- dglmstarma(observations, wlist = weights, family = vquasipoisson(),
                            control = list(max_fits = 1, print_progress = FALSE))
    mean_link <- matrix(double_fit$mean$design_matrix %*% double_fit$mean$coefficients,
                        nrow(observations))
    expect_equal(fitted(double_fit), exp(mean_link))
})

test_that("inhomogeneous intercept columns follow the feedback columns", {
    observations <- matrix(c(2, 5, 4, 1, 3, 6, 5, 2, 3, 4,
                             3, 5, 7, 4, 2, 3, 4, 8, 4, 2), nrow = 2)
    model <- list(intercept = "inhomogeneous", past_obs = 0, past_mean = 0)
    initial <- list(intercept = c(1, 1), past_obs = matrix(0.2), past_mean = matrix(0.3))
    fit <- glmstarma(observations, model = model, wlist = list(diag(2)), family = vpoisson(),
                    control = list(parameter_init = initial, maxit = 1L))

    expected <- kronecker(matrix(1, nrow = ncol(observations) - 1L), diag(2))
    expect_equal(fit$design_matrix[, 2:3, drop = FALSE], expected)
})

test_that("feedback derivatives agree with finite differences", {
    observations <- c(2, 5, 1, 3, 6, 2, 4, 3)
    model <- list(past_obs = 0, past_mean = 0)
    initial <- list(intercept = 1, past_obs = matrix(0.2), past_mean = matrix(0.3))
    initial_link <- 0.9

    for (link in c("log", "softplus")) {
        fit <- glmstarma(matrix(observations, nrow = 1), model = model,
                        wlist = list(matrix(1)), family = vpoisson(link),
                        control = list(parameter_init = initial,
                                       init_link = matrix(initial_link), maxit = 1L))
        past_observations <- if (link == "log") log1p(observations) else observations
        feedback <- if (link == "log") identity else function(x) log1p(exp(x))

        compute_link <- function(parameters) {
            values <- numeric(length(observations))
            values[1] <- initial_link
            for (t in seq.int(2L, length(values))) {
                values[t] <- parameters[1] * feedback(values[t - 1L]) +
                    parameters[2] + parameters[3] * past_observations[t - 1L]
            }
            values[-1L]
        }

        parameters <- coef(fit)
        step <- 1e-5
        expected <- vapply(seq_along(parameters), function(j) {
            delta <- numeric(length(parameters))
            delta[j] <- step
            (compute_link(parameters + delta) - compute_link(parameters - delta)) / (2 * step)
        }, numeric(length(observations) - 1L))
        expect_equal(fit$derivatives, expected, tolerance = 1e-6, info = link)
    }
})

test_that("empty and inactive lag terms are omitted from fitted models and simulations", {
    withr::local_seed(42)
    observations <- rbind(c(2, 4, 6, 9), c(3, 5, 8, 10))
    weights <- list(diag(2))
    empty_orders <- list(numeric(0), c(NA_real_, -1), matrix(0, 2, 2), matrix(0, 2, 0))

    for (orders in empty_orders) {
        lags <- 10L + seq_len(if (is.matrix(orders)) ncol(orders) else length(orders))
        model <- list(intercept = "homogeneous", past_obs = orders, past_mean = orders,
                      past_obs_time_lags = lags, past_mean_time_lags = lags)
        fit <- glmstarma(observations, model, wlist = weights, family = vpoisson())
        expect_equal(coef(fit), log(mean(observations)), tolerance = 1e-6)
        expect_identical(names(fit$model), "intercept")

        double_fit <- dglmstarma(observations, model_mean = model, model_dispersion = model,
                                 family = vquasipoisson(), wlist = weights,
                                 control = list(max_fits = 1, print_progress = FALSE))
        expect_identical(names(double_fit$mean$model), "intercept")
        expect_identical(names(double_fit$dispersion$model), "intercept")

        simulation <- glmstarma.sim(2, list(intercept = 1), model, family = vpoisson(),
                                     wlist = weights, n_start = 1L)
        expect_identical(names(simulation$model), "intercept")
        expect_equal(simulation$link_values, matrix(1, 2, 2))
    }

    fit <- glmstarma(observations, list(past_mean = matrix(0)), wlist = weights, family = vpoisson())
    expect_identical(names(fit$model), "intercept")
})

test_that("active feedback requires an active autoregressive term", {
    observations <- rbind(c(2, 4, 6, 9), c(3, 5, 8, 10))
    weights <- list(diag(2))
    model <- list(intercept = "homogeneous", past_obs = matrix(0), past_mean = 0)

    expect_error(glmstarma(observations, model, wlist = weights, family = vpoisson()),
                 "without regression on past observations")
    expect_error(glmstarma.sim(2, list(intercept = 1, past_mean = 0.2), model,
                               family = vpoisson(), wlist = weights),
                 "Autoregressive part")
})

test_that("explicit time lags are positive representable integers", {
    invalid <- list(0, -1, 1.5, NA_real_, NaN, Inf, .Machine$integer.max + 1,
                    "1", matrix(1))
    for (lag in invalid) {
        expect_error(check_orders(0, lag), "Time lags must be a numeric vector of positive integers")
    }
    expect_error(check_orders(c(0, 0), c(1.1, 1.9)),
                 "Time lags must be a numeric vector of positive integers")
    expect_error(check_orders(c(0, 0), c(2, 2)), "Time lags must be unique")
    expect_equal(check_orders(0, .Machine$integer.max)$time_lags, .Machine$integer.max)

    observations <- matrix(c(2, 5, 4, 1, 3, 6, 5, 2, 3, 4,
                             3, 5, 7, 4, 2, 3, 4, 8, 4, 2), nrow = 2)
    lags <- c(3, 1)
    fit <- glmstarma(observations, model = list(past_obs = c(0, 0), past_obs_time_lags = lags),
                    wlist = list(diag(2)), family = vpoisson())
    expect_equal(fit$model$past_obs_time_lags, lags)
    times <- seq.int(max(lags) + 1, ncol(observations))
    expected <- vapply(lags, function(lag) {
        as.vector(log1p(observations[, times - lag, drop = FALSE]))
    }, numeric(length(times) * nrow(observations)))
    expect_equal(fit$design_matrix[, 2:3, drop = FALSE], expected)
})

testthat::skip_on_cran()
test_that("ts is validated", {
    dat <- chickenpox_test_data()
    chickenpox <- dat$chickenpox
    population_hungary <- dat$population_hungary
    W_hungary <- dat$W_hungary
    covariates <- list(population = population_hungary, 
                       season_cos = SpatialConstant(cos(2 * pi / 52 * 1:522)),
                       season_sin = SpatialConstant(sin(2 * pi / 52 * 1:522)))
    # valid case
    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                        covariates = covariates, family = vpoisson("log"))
    expect_s3_class(result, "glmstarma")
    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                        covariates = covariates, family = vnegative.binomial("log"))
    expect_s3_class(result, "glmstarma")

    # invalid case: non-matrix input
    chickenpox_vec <- as.vector(chickenpox)
    expect_error(glmstarma(chickenpox_vec, list(past_obs = 1), wlist = W_hungary, 
                          covariates = covariates, family = vpoisson("log")))
    # invalid case: non-numeric input
    chickenpox_char <- matrix(as.character(chickenpox), nrow = nrow(chickenpox), ncol = ncol(chickenpox))
    expect_error(glmstarma(chickenpox_char, list(past_obs = 1), wlist = W_hungary, 
                          covariates = covariates, family = vpoisson("log")))
    # invalid case: family is missing
    expect_error(glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                          covariates = covariates))

    # invalid case: missing values
    chickenpox_na <- chickenpox
    chickenpox_na[1,10] <- NA
    expect_error(glmstarma(chickenpox_na, list(past_obs = 1), wlist = W_hungary, 
                          covariates = covariates, family = vpoisson("log")))
    # invalid case: Inf values
    chickenpox_inf <- chickenpox
    chickenpox_inf[1,10] <- Inf
    expect_error(glmstarma(chickenpox_inf, list(past_obs = 1), wlist = W_hungary, 
                          covariates = covariates, family = vpoisson("log")))
    # invalid case: negative values for count data distribution
    chickenpox_neg <- chickenpox
    chickenpox_neg[1,10] <- -5
    expect_error(glmstarma(chickenpox_neg, list(past_obs = 1), wlist = W_hungary, 
                          covariates = covariates, family = vpoisson("log")))
    expect_error(glmstarma(chickenpox_neg, list(past_obs = 1), wlist = W_hungary, 
                          covariates = covariates, family = vquasipoisson("log")))
    expect_error(glmstarma(chickenpox_neg, list(past_obs = 1), wlist = W_hungary, 
                          covariates = covariates, family = vnegative.binomial("log")))
    expect_error(glmstarma(chickenpox_neg, list(past_obs = 1), wlist = W_hungary, 
                          covariates = covariates, family = vbinomial("softclipping", size = max(chickenpox))))
    expect_error(glmstarma(chickenpox_neg, list(past_obs = 1), wlist = W_hungary, 
                          covariates = covariates, family = vquasibinomial("softclipping", size = max(chickenpox))))
    # invalid case: non-integer values for count data distribution
    chickenpox_nonint <- chickenpox
    chickenpox_nonint[1,10] <- 3.7
    expect_error(glmstarma(chickenpox_nonint, list(past_obs = 1), wlist = W_hungary, 
                          covariates = covariates, family = vpoisson("log")))
    expect_error(glmstarma(chickenpox_nonint, list(past_obs = 1), wlist = W_hungary, 
                          covariates = covariates, family = vquasipoisson("log")))
    expect_error(glmstarma(chickenpox_nonint, list(past_obs = 1), wlist = W_hungary, 
                          covariates = covariates, family = vnegative.binomial("log")))
    expect_error(glmstarma(chickenpox_nonint, list(past_obs = 1), wlist = W_hungary, 
                          covariates = covariates, family = vbinomial("softclipping", size = max(chickenpox))))
    expect_error(glmstarma(chickenpox_nonint, list(past_obs = 1), wlist = W_hungary, 
                          covariates = covariates, family = vquasibinomial("softclipping", size = max(chickenpox))))
    # invalid case: values above n for binomial distribution
    chickenpox_binom <- chickenpox
    chickenpox_binom[1,10] <- max(chickenpox) + 10
    expect_error(glmstarma(chickenpox_binom, list(past_obs = 1), wlist = W_hungary, 
                          covariates = covariates, family = vbinomial("softclipping", size = max(chickenpox))))
    expect_error(glmstarma(chickenpox_binom, list(past_obs = 1), wlist = W_hungary, 
                          covariates = covariates, family = vquasibinomial("softclipping", size = max(chickenpox))))
    # invalid case: zero values for positive continuous distribution
    chickenpox_cont <- chickenpox
    chickenpox_cont[1,10] <- 0
    expect_error(glmstarma(chickenpox_cont, list(past_obs = 1), wlist = W_hungary, 
                          covariates = covariates, family = vgamma("log")))
    expect_error(glmstarma(chickenpox_cont, list(past_obs = 1), wlist = W_hungary, 
                          covariates = covariates, family = vinverse.gaussian("log")))
    # normal distr. case:
    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                        covariates = covariates, family = vnormal("identity"))
    print(result)
    expect_s3_class(result, "glmstarma")
})

testthat::skip_on_cran()
test_that("model is handled correctly", {
    dat <- chickenpox_test_data()
    chickenpox <- dat$chickenpox
    population_hungary <- dat$population_hungary
    W_hungary <- dat$W_hungary
    covariates <- list(population = population_hungary, 
                       season_cos = SpatialConstant(cos(2 * pi / 52 * 1:522)),
                       season_sin = SpatialConstant(sin(2 * pi / 52 * 1:522)))
    # valid model: no covariate orders specified (spatial orders default to 0)
    model_orders <- list(intercept = "homogeneous", past_obs = 1, past_mean = 1)
    result <- glmstarma(chickenpox, model_orders, wlist = W_hungary, 
                        covariates = covariates, family = vpoisson("log"))
    expect_s3_class(result, "glmstarma")
    expect_true(is.matrix(result$model$covariates))
    expect_equal(nrow(result$model$covariates), 1)
    expect_equal(ncol(result$model$covariates), 3)
    expect_true(all(result$model$covariates == 1L))

    # invalid model: negative time lags or zero or NA, Inf
    model_orders <- list(intercept = "homogeneous", past_obs = 1, past_mean = 1,
                         past_obs_time_lags = -1)
    expect_error(glmstarma(chickenpox, model_orders, wlist = W_hungary, 
                        covariates = covariates, family = vpoisson("log")))

    model_orders <- list(intercept = "homogeneous", past_obs = 1, past_mean = 1,
                         past_mean_time_lags = -1)
    expect_error(glmstarma(chickenpox, model_orders, wlist = W_hungary, 
                        covariates = covariates, family = vpoisson("log")))

    model_orders <- list(intercept = "homogeneous", past_obs = 1, past_mean = 1,
                         past_obs_time_lags = NA)
    expect_error(glmstarma(chickenpox, model_orders, wlist = W_hungary, 
                        covariates = covariates, family = vpoisson("log")))
    model_orders <- list(intercept = "homogeneous", past_obs = 1, past_mean = 1,
                         past_mean_time_lags = NA)
    expect_error(glmstarma(chickenpox, model_orders, wlist = W_hungary, 
                        covariates = covariates, family = vpoisson("log")))

    model_orders <- list(intercept = "homogeneous", past_obs = 1, past_mean = 1,
                         past_obs_time_lags = Inf)
    expect_error(glmstarma(chickenpox, model_orders, wlist = W_hungary, 
                        covariates = covariates, family = vpoisson("log")))

    model_orders <- list(intercept = "homogeneous", past_obs = 1, past_mean = 1,
                         past_mean_time_lags = Inf)
    expect_error(glmstarma(chickenpox, model_orders, wlist = W_hungary, 
                        covariates = covariates, family = vpoisson("log")))

    # invalid model: time lags too large >= ncol(ts)
    model_orders <- list(intercept = "homogeneous", past_obs = 1, past_mean = 1,
                         past_obs_time_lags = 600)
    expect_error(glmstarma(chickenpox, model_orders, wlist = W_hungary, 
                        covariates = covariates, family = vpoisson("log")))

    # invalid model: no regression on past observations when past_mean is specified
    model_orders <- list(intercept = "homogeneous", past_mean = 1)
    expect_error(glmstarma(chickenpox, model_orders, wlist = W_hungary, 
                        covariates = covariates, family = vpoisson("log")))
    # invalid model: intercept is not "homogeneous" or "inhomogeneous"
    model_orders <- list(intercept = "invalid_value", past_obs = 1, past_mean = 1)
    expect_error(glmstarma(chickenpox, model_orders, wlist = W_hungary, 
                        covariates = covariates, family = vpoisson("log")))
    # valid model: no regression either on past observations or past mean
    model_orders <- list(intercept = "homogeneous")
    result <- glmstarma(chickenpox, model_orders, wlist = W_hungary, 
                        covariates = covariates, family = vpoisson("log"))
    expect_s3_class(result, "glmstarma")
    # valid model: only regression on past observations
    model_orders <- list(intercept = "homogeneous", past_obs = 1)
    result <- glmstarma(chickenpox, model_orders, wlist = W_hungary, 
                        covariates = covariates, family = vpoisson("log"))
    expect_s3_class(result, "glmstarma")
    # valid model: pure intercept model
    model_orders <- list(intercept = "homogeneous")
    result <- glmstarma(chickenpox, model_orders, wlist = W_hungary, family = vpoisson("log"))
    expect_s3_class(result, "glmstarma")
    model_orders <- list(intercept = "inhomogeneous")
    result <- glmstarma(chickenpox, model_orders, wlist = W_hungary, family = vpoisson("log"))
    expect_s3_class(result, "glmstarma")
    
    # valid model: spatial order can be given as binary matrix
    model_orders <- list(intercept = "homogeneous", past_obs = matrix(1, nrow = 2, ncol = 1), 
                    past_mean = matrix(c(0, 1), nrow = 2, ncol = 1))
    result <- glmstarma(chickenpox, model_orders, wlist = W_hungary, 
                        covariates = covariates, family = vpoisson("log"))
    expect_s3_class(result, "glmstarma")
})

testthat::skip_on_cran()
test_that("covariates dimensions are validated", {
    dat <- chickenpox_test_data()
    chickenpox <- dat$chickenpox
    population_hungary <- dat$population_hungary
    W_hungary <- dat$W_hungary
    # valid covariates
    covariates <- list(population = population_hungary, 
                       season_cos = SpatialConstant(cos(2 * pi / 52 * 1:522)),
                       season_sin = SpatialConstant(sin(2 * pi / 52 * 1:522)))
    model_orders <- list(intercept = "homogeneous", past_obs = 1, past_mean = 1)
    result <- glmstarma(chickenpox, model_orders, wlist = W_hungary, 
                        covariates = covariates, family = vpoisson("log"))
    expect_s3_class(result, "glmstarma")
    # invalid covariates dimension (TimeConstant length)
    covariates_invalid1 <- list(population = TimeConstant(population_hungary[1:10, 1]), 
                                season_cos = SpatialConstant(cos(2 * pi / 52 * 1:522)),
                                season_sin = SpatialConstant(sin(2 * pi / 52 * 1:522)))
    expect_error(glmstarma(chickenpox, model_orders, wlist = W_hungary, 
                        covariates = covariates_invalid1, family = vpoisson("log")))
    # incorrect covariates dimensions (SpatialConstant length)
    covariates_invalid2 <- list(population = population_hungary, 
                                season_cos = SpatialConstant(cos(2 * pi / 52 * 1:52)),
                                season_sin = SpatialConstant(sin(2 * pi / 52 * 1:52)))
    expect_error(glmstarma(chickenpox, model_orders, wlist = W_hungary, 
                        covariates = covariates_invalid2, family = vpoisson("log")))
    # incorrect covariate dimensions (SpatialConstant is too long, warning case)
    covariates_invalid3 <- list(population = population_hungary, 
                                season_cos = SpatialConstant(cos(2 * pi / 52 * 1:600)),
                                season_sin = SpatialConstant(sin(2 * pi / 52 * 1:600)))
    expect_warning(glmstarma(chickenpox, model_orders, wlist = W_hungary, 
                        covariates = covariates_invalid3, family = vpoisson("log")))
    # incorrect covariate dimensions (matrix covariates with wrong nrow)
    covariates_invalid4 <- list(population = population_hungary[1:10,], 
                                season_cos = SpatialConstant(cos(2 * pi / 52 * 1:522)),
                                season_sin = SpatialConstant(sin(2 * pi / 52 * 1:522)))
    expect_error(glmstarma(chickenpox, model_orders, wlist = W_hungary, 
                        covariates = covariates_invalid4, family = vpoisson("log")))
    # incorrect covariate dimensions (matrix covariates with wrong ncol, too few columns)
    covariates_invalid5 <- list(population = population_hungary[, 1:100], 
                                season_cos = SpatialConstant(cos(2 * pi / 52 * 1:522)),
                                season_sin = SpatialConstant(sin(2 * pi / 52 * 1:522)))
    expect_error(glmstarma(chickenpox, model_orders, wlist = W_hungary, 
                        covariates = covariates_invalid5, family = vpoisson("log")))
    # incorrect covariate dimensions (matrix covariates with wrong ncol, too many columns, warning case)
    covariates_invalid6 <- list(population = cbind(population_hungary, 0), 
                                season_cos = SpatialConstant(cos(2 * pi / 52 * 1:522)),
                                season_sin = SpatialConstant(sin(2 * pi / 52 * 1:522)))
    expect_warning(glmstarma(chickenpox, model_orders, wlist = W_hungary, 
                        covariates = covariates_invalid6, family = vpoisson("log")))
    # covariates can be named or unnamed
    covariates_unnamed <- list(population_hungary, 
                               SpatialConstant(cos(2 * pi / 52 * 1:522)),
                               SpatialConstant(sin(2 * pi / 52 * 1:522)))
    result <- glmstarma(chickenpox, model_orders, wlist = W_hungary, 
                        covariates = covariates_unnamed, family = vpoisson("log"))
    expect_s3_class(result, "glmstarma")
    covariates2 <- list(population = population_hungary, 
                        season_cos = SpatialConstant(cos(2 * pi / 52 * 1:522)),
                        SpatialConstant(sin(2 * pi / 52 * 1:522)))
    result <- glmstarma(chickenpox, model_orders, wlist = W_hungary, 
                        covariates = covariates2, family = vpoisson("log"))
    expect_s3_class(result, "glmstarma")
})

testthat::skip_on_cran()
test_that("wlist arguments are validated", {
    dat <- chickenpox_test_data()
    chickenpox <- dat$chickenpox
    population_hungary <- dat$population_hungary
    W_hungary <- dat$W_hungary
    # valid covariates
    covariates <- list(population = population_hungary, 
                       season_cos = SpatialConstant(cos(2 * pi / 52 * 1:522)),
                       season_sin = SpatialConstant(sin(2 * pi / 52 * 1:522)))
    # too few matrices wlist
    expect_error(glmstarma(chickenpox, list(past_obs = 2), wlist = W_hungary, 
                        covariates = covariates, family = vpoisson("log")))
    # wlist is not a list
    expect_error(glmstarma(chickenpox, list(past_obs = 2), wlist = "not_a_list", 
                        covariates = covariates, family = vpoisson("log")))
    expect_error(glmstarma(chickenpox, list(past_obs = 2), wlist = W_hungary[[1]], 
                        covariates = covariates, family = vpoisson("log")))
    # wlist not specified
    expect_error(glmstarma(chickenpox, list(past_obs = 1), covariates = covariates, 
                            wlist_past_mean = W_hungary, family = vpoisson("log")))
    expect_error(glmstarma(chickenpox, list(past_obs = 1), covariates = covariates, 
                            wlist_covariates = W_hungary, family = vpoisson("log")))
    # wlist_past_mean has not enough matrices
    expect_error(glmstarma(chickenpox, list(past_obs = 1, past_mean = 2), wlist = W_hungary, 
                            covariates = covariates, wlist_past_mean = W_hungary, family = vpoisson("log")))
    # wlist_covariates has not enough matrices
    expect_error(glmstarma(chickenpox, list(past_obs = 1, covariates = c(2, 2, 2)), wlist = W_hungary, 
                            covariates = covariates, wlist_covariates = W_hungary, family = vpoisson("log")))
    # elements of wlist are not numeric matrices
    W_invalid <- W_hungary
    W_invalid[[1]] <- "not_a_matrix"
    expect_error(glmstarma(chickenpox, list(past_obs = 1), wlist = W_invalid, 
                        covariates = covariates, family = vpoisson("log")))
    # elements of wlist are not of the same dimension
    W_invalid2 <- W_hungary
    W_invalid2[[1]] <- diag(50)
    expect_error(glmstarma.sim(200, parameter, model_orders, W_invalid2, covariates, family = fam))
    # correct case: sparse matrices
    W_sparse <- lapply(W_hungary, function(mat) as(mat, "dgCMatrix"))
    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_sparse, 
                        covariates = covariates, family = vpoisson("log"))
    expect_s3_class(result, "glmstarma")
    # correct case: mixed dense and sparse matrices
    W_mixed <- W_hungary
    W_mixed[[1]] <- as(W_mixed[[1]], "dgCMatrix")
    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_mixed, 
                        covariates = covariates, family = vpoisson("log"))
    expect_s3_class(result, "glmstarma")
})



testthat::skip_on_cran()
test_that("covariates are checked", {
    dat <- chickenpox_test_data()
    chickenpox <- dat$chickenpox
    population_hungary <- dat$population_hungary
    W_hungary <- dat$W_hungary
    # valid covariates
    covariates <- list(population = population_hungary, 
                       season_cos = SpatialConstant(cos(2 * pi / 52 * 1:522)),
                       season_sin = SpatialConstant(sin(2 * pi / 52 * 1:522)))
    # negative covariate values for linear model (does not allow these)
    expect_error(glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                        covariates = covariates, family = vpoisson("identity")))
    covariates_matrix <- covariates
    covariates_matrix$population <- covariates_matrix$population[5, 10] <- -10
    expect_error(glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                        covariates = covariates_matrix[1], family = vpoisson("identity")))
    
    # categorical covariates
    covariates_categorical <- list(category = matrix(sample(letters, 522 * 20, replace = TRUE), ncol = 522, nrow = 20))
    expect_error(glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                        covariates = covariates_categorical, family = vpoisson("log")))

    # covariates not a matrix of SpaceConstant or TimeConstant objects
    covariates_invalid <- list(population = population_hungary,
                               season_cos = cos(2 * pi / 52 * 1:522),
                               season_sin = sin(2 * pi / 52 * 1:522))
    expect_error(glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                        covariates = covariates_invalid, family = vpoisson("log")))             
})
