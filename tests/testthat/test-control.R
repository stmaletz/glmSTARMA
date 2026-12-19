test_that("control arguments used as native scalars are validated", {
    expect_error(glmstarma.control(maxit = integer(0)), "maxit")
    expect_error(glmstarma.control(maxit = 1.5), "maxit")
    expect_error(glmstarma.control(trace = NA_integer_), "trace")
    expect_error(glmstarma.control(constraint_tol = c(1e-8, 1e-6)), "constraint_tol")
    expect_error(glmstarma.control(fnscale = Inf), "fnscale")
    expect_error(glmstarma_sim.control(use_sparsity = c(TRUE, FALSE)), "use_sparsity")
    expect_error(glmstarma_sim.control(return_burn_in = NA), "return_burn_in")
    expect_error(dglmstarma.control(max_fits = .Machine$integer.max), "max_fits")
    expect_error(dglmstarma.control(constrained_dispersion = logical(0)), "constrained_dispersion")
    expect_error(dglmstarma.control(print_progress = c(TRUE, FALSE)), "print_progress")
    expect_identical(glmstarma.control(abstol = -Inf)$abstol, -Inf)
    expect_identical(dglmstarma.control(upper_dispersion = Inf)$upper_dispersion, Inf)
})

test_that("fitting options from dots and a control list are combined", {
    ts <- rbind(c(2, 4, 3, 5), c(5, 2, 3, 6))
    weights <- list(diag(2))
    fit <- function(...) glmstarma(ts, wlist = weights, family = vnormal(), ...)

    combined <- fit(maxit = 50L, control = list(use_sparsity = FALSE))
    expect_equal(combined$control$maxit, 50L)
    expect_false(combined$control$use_sparsity)
    expect_error(fit(maxit = 50L, control = list(maxit = 100L)), "maxit.*multiple actual arguments")
    expect_error(fit(dispersion = 2), "Unknown control options.*dispersion")

    positional <- glmstarma(ts, list(), weights, vnormal(), NULL, NULL, NULL,
                            list(maxit = 50L, use_sparsity = FALSE))
    expect_equal(positional$control, combined$control)
})

test_that("fitting validates start parameters and link matrices before entering native code", {
    native_call <- function(...) stop("Native code was called.")
    local_mocked_bindings(glmstarma_cpp = native_call, dglmstarma_cpp = native_call)
    ts <- matrix(1:16, nrow = 2)
    weights <- list(diag(2))
    model <- list(past_obs = 0, past_obs_time_lags = 2, past_mean = 0)
    fit <- function(...) {
        glmstarma(ts, model, weights, vpoisson(), control = list(...))
    }
    initial <- list(intercept = 0.5, past_obs = matrix(0.1), past_mean = matrix(0.2))

    expect_error(fit(parameter_init = list(0.5, 0.1, 0.2)), "parameter_init.*named")
    expect_error(fit(parameter_init = c(initial, list(intercept = 1))), "parameter_init.*unique")
    expect_error(fit(parameter_init = c(initial, list(other = 1))), "parameter_init.*other")
    expect_error(fit(parameter_init = list(intercept = c(0.5, 1))), "parameter_init.*intercept")
    expect_error(fit(parameter_init = list(intercept = Inf)), "parameter_init.*intercept")
    expect_error(fit(parameter_init = list(intercept = 0.5)), "parameter_init.*past_obs")
    expect_error(fit(parameter_init = utils::modifyList(initial, list(past_obs = matrix(1:2)))),
                 "parameter_init.*past_obs.*Dimensions")
    expect_error(fit(parameter_init = utils::modifyList(initial, list(past_mean = matrix(NA_real_)))),
                 "parameter_init.*past_mean.*finite")
    expect_error(fit(parameter_init = c(initial, list(covariates = 1))),
                 "parameter_init.*covariates.*inactive")
    expect_error(fit(init_link = matrix(1, 2, 1)), "init_link.*2 rows and 2 columns")
    expect_error(fit(init_link = matrix("1", 2, 2)), "init_link.*finite numeric matrix")
    expect_error(fit(init_link = matrix(Inf, 2, 2)), "init_link.*finite numeric matrix")

    expect_error(dglmstarma(ts, model_mean = model, wlist = weights,
                           family = vquasipoisson(),
                           control = list(init_link = matrix(1, 1, 2))),
                 "init_link.*2 rows and 2 columns")
    expect_error(dglmstarma(ts, model_dispersion = model, wlist = weights,
                           family = vquasipoisson(),
                           control = list(init_dispersion = matrix(1, 2, 1))),
                 "init_dispersion.*2 rows and 2 columns")
    expect_error(dglmstarma(ts, model_dispersion = model, wlist = weights,
                           family = vquasipoisson(),
                           control = list(parameter_init_dispersion = list(intercept = 0.5))),
                 "parameter_init_dispersion.*past_obs")
})

test_that("parameter-based GLM link initialization uses the starting coefficients", {
    ts <- matrix(c(2, 5, 4, 1, 3, 6, 5, 2, 3, 4,
                   3, 5, 7, 4, 2, 3, 4, 8, 4, 2), nrow = 2)
    model <- list(intercept = "inhomogeneous", past_obs = 0,
                  past_obs_time_lags = 2, past_mean = 0)
    initial <- list(intercept = c(0.5, 1), past_obs = matrix(0.1),
                    past_mean = matrix(0.2), covariates = matrix(numeric(0), 0, 0))
    fit <- function(init_link, parameters = initial) {
        glmstarma(ts, model, list(diag(2)), vpoisson(),
                  control = list(parameter_init = parameters, init_link = init_link, maxit = 1L))
    }

    expected <- mean(initial$intercept) / (1 - (0.1 + 0.2))
    from_parameters <- fit("parameter")
    from_matrix <- fit(matrix(expected, 2, 2))
    expect_equal(from_parameters$link_values[, 1:2], matrix(expected, 2, 2))
    expect_equal(from_parameters$link_values, from_matrix$link_values)
    expect_equal(coef(from_parameters), coef(from_matrix))
    expect_equal(coef(fit("parameter", utils::modifyList(initial, list(past_obs = 0.1)))),
                 coef(from_matrix))
    fitted_parameters <- coef(from_matrix, asList = TRUE)
    expect_equal(coef(fit("parameter", fitted_parameters)),
                 coef(fit("parameter", utils::modifyList(
                     fitted_parameters, list(intercept = drop(fitted_parameters$intercept))
                 ))))
    expect_error(fit("parameter", utils::modifyList(initial, list(past_obs = matrix(0.8)))),
                 "init_link.*parameter.*finite")
})

testthat::skip_on_cran()
test_that("different control parameters work for glmstarma", {
    dat <- chickenpox_test_data()
    chickenpox <- dat$chickenpox
    population_hungary <- dat$population_hungary
    W_hungary <- dat$W_hungary
    covariates <- list(population = population_hungary, 
                       season_cos = SpatialConstant(cos(2 * pi / 52 * 1:522)),
                       season_sin = SpatialConstant(sin(2 * pi / 52 * 1:522)))
    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                    covariates = covariates, family = vpoisson("log"),
                    control = list(parameter_init = list(intercept = 1.5, 
                                                         past_obs = matrix(c(0.5, 0.1), nrow = 2),
                                                         covariates = matrix(c(0.1, 0.1, 0.5), nrow = 1)), maxit = 100L))
    expect_s3_class(result, "glmstarma")
    
    set.seed(123)
    result <- glmstarma(chickenpox, list(past_obs = 1, past_mean = 1), wlist = W_hungary, 
                    covariates = covariates, family = vpoisson("log"),
                    control = list(init_link = matrix(runif(20, min = 1, max = 10), nrow = 20), maxit = 100L))
    expect_s3_class(result, "glmstarma")
    result <- glmstarma(chickenpox, list(past_obs = 1, past_mean = 1), wlist = W_hungary, 
                    covariates = covariates, family = vpoisson("log"),
                    control = list(init_link = "mean", maxit = 100L))
    expect_s3_class(result, "glmstarma")
    set.seed(123)
    result <- glmstarma(chickenpox, list(past_obs = 1, past_mean = 1), wlist = W_hungary, 
                    covariates = covariates, family = vpoisson("log"),
                    control = list(parameter_init = "random", maxit = 100L))
    expect_s3_class(result, "glmstarma")
    covariates$season_cos <- covariates$season_cos + 1
    covariates$season_sin <- covariates$season_sin + 1 
    result <- glmstarma(chickenpox, list(past_obs = 1, past_mean = 1), wlist = W_hungary, 
                    covariates = covariates, family = vpoisson("identity"),
                    control = list(parameter_init = "random", maxit = 100L))
    expect_s3_class(result, "glmstarma")                                                   

    # Constrained optimization
    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                        covariates = covariates, family = vpoisson("log"),
                        control = list(constrained = FALSE, maxit = 100L))
    expect_s3_class(result, "glmstarma")

    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                        covariates = covariates, family = vpoisson("log"),
                        control = list(constrain_method = "sum_of_absolutes", maxit = 100L))
    expect_s3_class(result, "glmstarma")

    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                        covariates = covariates, family = vpoisson("log"),
                        control = list(constrain_method = "absolute_sum", maxit = 100L))
    expect_s3_class(result, "glmstarma")

    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                        covariates = covariates, family = vpoisson("softplus"),
                        control = list(constrain_method = "soft", maxit = 100L))
    expect_s3_class(result, "glmstarma")

    # Optimization algorithm
    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                        covariates = covariates, family = vpoisson("log"),
                        control = list(method = "optim", maxit = 100L))   
    expect_s3_class(result, "glmstarma")

    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                        family = vpoisson("identity"),
                        control = list(method = "optim", maxit = 100L))                       
    expect_s3_class(result, "glmstarma")

})




testthat::skip_on_cran()
test_that("different control parameters work for dglmstarma", {
    # Simulate data
    set.seed(42)
    n_obs <- 200L
    W <- generateW("rectangle", 100, 2, 10)
    model_orders_mean <- list(intercept = "homogeneous", 
                              past_obs = 2, past_mean = 1, 
                              covariates = c(0, 0))
    model_orders_dispersion <- list(intercept = "homogeneous", 
                                    past_obs = 1, 
                                    covariates = c(0, 0))

    covariates_mean <- list(season = SpatialConstant(sin(2 * pi / 12 * seq(n_obs))),
                            location = TimeConstant(rnorm(100, sd = 0.81)))

    covariates_dispersion <- list(season = SpatialConstant(sin(2 * pi / 24 * seq(n_obs))),
                                  location = TimeConstant(runif(100)))

    params_mean <- list(intercept = 0.6, 
                        past_mean = matrix(c(0.2, 0.1), nrow = 2), 
                        past_obs = matrix(c(0.2, 0.1, 0.05), nrow = 3), 
                        covariates = matrix(c(0.9, 0.2), ncol = 2))
    params_dispersion <- list(intercept = 0.5, 
                              past_obs = matrix(c(0.5, 0.2), nrow = 2), 
                              covariates = matrix(c(0.1, 0.75), ncol = 2))
    family <- vnormal(copula = "frank", copula_param = 2)
    sim <- dglmstarma.sim(n_obs, params_mean, params_dispersion, model_orders_mean, 
                   model_orders_dispersion, family = family,
                   wlist = W, pseudo_observations = "deviance", 
                   covariates_mean = covariates_mean,
                   covariates_dispersion = covariates_dispersion)

    # Parameter initialization
    result <- dglmstarma(sim$observations, model_orders_mean, model_orders_dispersion, family = vnormal(),
                         dispersion_link = "log", W, covariates_mean = covariates_mean, covariates_dispersion = covariates_dispersion,
                         control = list(parameter_init = params_mean,
                                        parameter_init_dispersion = params_dispersion,
                                        print_progress = FALSE))
    expect_s3_class(result, "dglmstarma")

    # Initialization of feedback term
    result <- dglmstarma(sim$observations, model_orders_mean, model_orders_dispersion, family = vnormal(),
                     dispersion_link = "log", W, covariates_mean = covariates_mean, covariates_dispersion = covariates_dispersion,
                     control = list(init_link = sim$link_values[, 1, drop = FALSE],
                                    maxit = 100,
                                    print_progress = FALSE))
    expect_s3_class(result, "dglmstarma")

    result <- dglmstarma(sim$observations, model_orders_mean, list(past_obs = 1, past_mean = 0), family = vnormal(),
                     dispersion_link = "log", W, covariates_mean = covariates_mean, covariates_dispersion = covariates_dispersion,
                     control = list(init_link = sim$link_values[, 1, drop = FALSE],
                                    maxit = 100,
                                    print_progress = FALSE))
    expect_s3_class(result, "dglmstarma")
})

# Use Dense matrix for W

testthat::skip_on_cran()
test_that("neighborhood matrix work", {
    dat <- chickenpox_test_data()
    chickenpox <- dat$chickenpox
    population_hungary <- dat$population_hungary
    W_hungary <- dat$W_hungary
    covariates <- list(population = population_hungary, 
                       season_cos = SpatialConstant(cos(2 * pi / 52 * 1:522)),
                       season_sin = SpatialConstant(sin(2 * pi / 52 * 1:522)))
    fam <- vpoisson("log")

    # Dense matrix because of user want to use dense matrix
    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                    covariates = covariates, family = fam,
                    control = list(maxit = 100L, use_sparsity = FALSE))
    expect_s3_class(result, "glmstarma")

    # density matrix because of sparsity threshold
    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                    covariates = covariates, family = fam,
                    control = list(maxit = 100L, sparsity_threshold = 0.001))
    expect_s3_class(result, "glmstarma")

    # matrix for past mean
    result <- glmstarma(chickenpox, list(past_obs = 1, past_mean = 1), wlist = W_hungary, 
                    covariates = covariates, family = fam, wlist_past_mean = W_hungary,
                    control = list(maxit = 100L))
    expect_s3_class(result, "glmstarma")

})







## Additional tests for code coverage
# Not indented for use

testthat::skip_on_cran()
test_that("cover more code", {
    dat <- chickenpox_test_data()
    chickenpox <- dat$chickenpox
    population_hungary <- dat$population_hungary
    W_hungary <- dat$W_hungary
    covariates <- list(population = population_hungary, 
                       season_cos = SpatialConstant(cos(2 * pi / 52 * 1:522)),
                       season_sin = SpatialConstant(sin(2 * pi / 52 * 1:522)))
    fam <- vpoisson("log")
    fam$estimate_dispersion <- TRUE
    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                    covariates = covariates, family = fam,
                    control = list(maxit = 100L, dispersion_est_type = "deviance"))
    expect_s3_class(result, "glmstarma")
    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                    covariates = covariates, family = fam,
                    control = list(maxit = 100L, dispersion_est_type = "pearson"))
    expect_s3_class(result, "glmstarma")


    fam <- vbinomial("logit", size = max(chickenpox))
    fam$estimate_dispersion <- TRUE
    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                    covariates = covariates, family = fam,
                    control = list(maxit = 100L, dispersion_est_type = "deviance"))
    expect_s3_class(result, "glmstarma")
    result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                    covariates = covariates, family = fam,
                    control = list(maxit = 100L, dispersion_est_type = "pearson"))
    expect_s3_class(result, "glmstarma")
})










