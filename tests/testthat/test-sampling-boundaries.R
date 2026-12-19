test_that("generalized Poisson inversion handles the endpoints of its support", {
    probability <- 1
    local_mocked_bindings(
        rCopula = function(n, copula) matrix(probability, nrow = n, ncol = 2L),
        .package = "copula"
    )
    model <- list(intercept = "homogeneous")
    weights <- list(diag(2))
    draw <- function(mean, dispersion) {
        family <- vquasipoisson("identity", dispersion = dispersion, copula = "normal",
                                copula_param = 0.4)
        glmstarma.sim(2L, list(intercept = mean), model, family = family,
                       wlist = weights, n_start = 1L)$observations
    }

    expect_equal(draw(4, 0.25), matrix(7, 2, 2))
    expect_error(draw(4, 2), "quantile at probability one is infinite")
    expect_error(draw(4, 1), "Poisson quantile is outside the supported integer range")

    probability <- 0.5
    expect_error(draw(1e308, 0.25), "generalized Poisson rate is outside")
    expect_error(draw(1e7, 0.25), "Could not normalize the generalized Poisson distribution")
    expect_equal(draw(.Machine$double.xmin * .Machine$double.eps, 16), matrix(0, 2, 2))

    probability <- -0.5
    expect_error(draw(4, 2), "Invalid mean, dispersion, or probability")
})

test_that("underdispersed samples agree with normalized masses at large counts", {
    probabilities <- c(0.2, 0.8)
    local_mocked_bindings(
        rCopula = function(n, copula) matrix(probabilities, nrow = n, byrow = TRUE),
        .package = "copula"
    )
    mean <- 5000
    dispersion <- 0.25
    theta <- mean / sqrt(dispersion)
    lambda <- 1 - 1 / sqrt(dispersion)
    counts <- seq.int(0, ceiling(-theta / lambda) - 1)
    rates <- theta + lambda * counts
    mass <- dpois(counts, rates) * theta / rates
    cumulative <- cumsum(mass / sum(mass))
    expected <- vapply(probabilities, function(p) counts[which(cumulative >= p)[1L]], numeric(1))

    for (method in c("build_up", "chop_down")) {
        family <- vquasipoisson("identity", dispersion = dispersion, sampling_method = method,
                                copula = "normal", copula_param = 0.4)
        sim <- glmstarma.sim(2L, list(intercept = mean), list(intercept = "homogeneous"),
                             family = family, wlist = list(diag(2)), n_start = 1L)
        expect_equal(sim$observations, matrix(expected, 2, 2))
    }
})

test_that("an inverse Gaussian draw reports an unrepresentable larger root", {
    withr::local_seed(217)
    local_mocked_bindings(
        rCopula = function(n, copula) matrix(1, nrow = n, ncol = 2L),
        .package = "copula"
    )
    mean <- .Machine$double.xmax
    family <- vinverse.gaussian("identity", dispersion = 1 / mean, copula = "normal",
                                copula_param = 0.4)

    expect_error(glmstarma.sim(2L, list(intercept = mean), list(intercept = "homogeneous"),
                               family = family, wlist = list(diag(2)), n_start = 1L),
                 "Inverse Gaussian sample is outside the representable positive range")
})

test_that("inverse Gaussian sampling keeps the smaller root when its intermediate scale overflows", {
    withr::local_seed(217)
    local_mocked_bindings(
        rCopula = function(n, copula) matrix(0.25, nrow = n, ncol = 2L),
        .package = "copula"
    )
    mean <- .Machine$double.xmax
    draw <- function(dispersion) {
        set.seed(217)
        family <- vinverse.gaussian("identity", dispersion = dispersion, copula = "normal",
                                    copula_param = 0.4)
        glmstarma.sim(25L, list(intercept = mean), list(intercept = "homogeneous"),
                       family = family, wlist = list(diag(2)), n_start = 1L)$observations
    }

    reference <- draw(mean / 4)
    small <- draw(mean)
    expect_true(any(small < (1 / mean) / 4))
    expect_equal(4 * (small / reference), matrix(1, 2, 25))
})

test_that("independent negative binomial simulation uses Poisson at modelled dispersion zero", {
    withr::local_seed(217)
    means <- c(4, 7)
    pseudo_means <- c(0.8, 2.4)
    model <- list(intercept = "inhomogeneous")
    sim <- dglmstarma.sim(3L, list(intercept = log(means)), list(intercept = log(pseudo_means)),
                          model, model, family = vnegative.binomial(),
                          wlist = list(diag(2)), n_start = 1L, return_burn_in = TRUE)

    set.seed(217)
    phi <- (pseudo_means[2L] - 1) / means[2L]
    expected <- replicate(4, c(rpois(1, means[1L]), rnbinom(1, size = 1 / phi, mu = means[2L])))
    expect_equal(sim$observations, expected)
    expect_equal(sim$dispersion_values, matrix(pseudo_means, 2, 4))
})
