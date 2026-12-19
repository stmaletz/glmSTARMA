# Test family functions

test_that("vnormal uses the native gaussian family", {
    family <- vnormal(dispersion = 2)
    expect_identical(family$distribution, "gaussian")

    weights <- list(diag(2))
    observations <- matrix(c(2, 4, 1, 5, 3, 6), nrow = 2)
    fit <- glmstarma(observations, wlist = weights, family = family)
    expect_equal(coef(fit), mean(observations), tolerance = 1e-6)

    dependent_family <- vnormal(dispersion = 2, copula = "normal", copula_param = 0.4)
    for (simulation_family in list(family, dependent_family)) {
        sim <- glmstarma.sim(ntime = 3, parameters = list(intercept = 3),
                             model = list(intercept = "homogeneous"),
                             family = simulation_family, wlist = weights)
        expect_equal(dim(sim$observations), c(2, 3))
        expect_true(all(is.finite(sim$observations)))
    }
})

test_that("binomial fits use the trial count of each location", {
    size <- c(10, 20)
    observations <- rbind(c(1, 3, 4, 6, 8), c(11, 12, 15, 13, 16))
    weights <- list(diag(2))
    family <- vbinomial("logit", size = size)
    fit <- glmstarma(observations, wlist = weights, family = family)

    probability <- sum(observations) / (ncol(observations) * sum(size))
    expected_means <- matrix(size * probability, nrow = 2, ncol = ncol(observations))
    expect_equal(fitted(fit), expected_means, tolerance = 1e-6)
    expect_equal(as.numeric(logLik(fit)), sum(dbinom(observations, size, probability, log = TRUE)))
    expect_equal(drop(fit$information), ncol(observations) * sum(size) *
                 probability * (1 - probability), tolerance = 1e-6)

    ar_fit <- glmstarma(observations, model = list(past_obs = 0),
                       wlist = weights, family = family)
    past_proportions <- observations[, -ncol(observations), drop = FALSE] / size
    expect_equal(ar_fit$design_matrix[, 2], as.vector(past_proportions))
})

test_that("quasibinomial fits use the trial count of each location", {
    size <- c(10, 20)
    observations <- rbind(c(1, 3, 4, 6, 8), c(11, 12, 15, 13, 16))
    family <- vquasibinomial("logit", size = size)
    fit <- glmstarma(observations, wlist = list(diag(2)), family = family,
                    control = list(dispersion_est_type = "pearson"))

    probability <- sum(observations) / (ncol(observations) * sum(size))
    expected_means <- matrix(size * probability, nrow = 2, ncol = ncol(observations))
    unit_variance <- size * probability * (1 - probability)
    dispersion <- sum((observations - expected_means)^2 / unit_variance) /
        (length(observations) - 1L)
    saturated <- dbinom(observations, size, observations / size, log = TRUE)
    binomial <- dbinom(observations, size, probability, log = TRUE)
    expected_likelihood <- sum(saturated - (saturated - binomial) / dispersion -
                               0.5 * log(dispersion))

    expect_equal(fitted(fit), expected_means, tolerance = 1e-6)
    expect_equal(fit$dispersion, dispersion, tolerance = 1e-6)
    expect_equal(as.numeric(logLik(fit)), expected_likelihood, tolerance = 1e-6)
    expect_equal(drop(fit$information), ncol(observations) * sum(unit_variance) /
                 dispersion, tolerance = 1e-6)
})

test_that("negative binomial samplers use inverse dispersion as size", {
    withr::local_seed(42)
    means <- c(4, 7, 5)
    dispersion <- c(0, 0.3, 0.6)
    sites <- seq_along(means)
    weights <- list(diag(length(means)))
    model <- list(intercept = "inhomogeneous")
    parameters <- list(intercept = means)
    control <- list(return_burn_in = TRUE)
    copula_model <- copula::ellipCopula("normal", param = 0.4, dim = length(means))

    expected_independent <- replicate(4, vapply(sites, function(i) {
        if (dispersion[i] == 0) {
            rpois(1, means[i])
        } else {
            rnbinom(1, size = 1 / dispersion[i], mu = means[i])
        }
    }, numeric(1)))

    set.seed(42)
    independent <- glmstarma.sim(3, parameters, model, wlist = weights, n_start = 1L,
                                 family = vnegative.binomial("identity", dispersion = dispersion),
                                 control = control)
    expect_equal(independent$observations, expected_independent)

    set.seed(42)
    expected_dependent <- replicate(4, {
        uniforms <- drop(copula::rCopula(1, copula_model))
        vapply(sites, function(i) {
            if (dispersion[i] == 0) {
                qpois(uniforms[i], means[i])
            } else {
                qnbinom(uniforms[i], size = 1 / dispersion[i], mu = means[i])
            }
        }, numeric(1))
    })

    set.seed(42)
    family <- vnegative.binomial("identity", dispersion = dispersion,
                                copula = "normal", copula_param = 0.4)
    dependent <- glmstarma.sim(3, parameters, model, family = family,
                               wlist = weights, n_start = 1L, control = control)
    expect_equal(dependent$observations, expected_dependent)

    set.seed(42)
    double <- dglmstarma.sim(3, parameters, list(intercept = 1 + dispersion * means),
                            model, model, family = family, dispersion_link = "identity",
                            wlist = weights, n_start = 1L, control = control)
    expect_equal(double$observations, expected_dependent)
})

test_that("negative binomial dispersion estimates respect the Poisson boundary", {
    weights <- list(diag(2))
    underdispersed <- matrix(rep(c(3, 4), 10), nrow = 2)
    poisson <- glmstarma(underdispersed, wlist = weights, family = vpoisson())
    negative_binomial <- glmstarma(underdispersed, wlist = weights, family = vnegative.binomial())

    expect_equal(negative_binomial$dispersion, 0)
    expect_equal(logLik(negative_binomial), logLik(poisson))

    overdispersed <- matrix(rep(c(0, 10, 0, 15), 5), nrow = 2)
    fit <- glmstarma(overdispersed, wlist = weights, family = vnegative.binomial())
    means <- fitted(fit)
    expected <- sum(((overdispersed - means)^2 / means - 1) / means) /
        (length(overdispersed) - length(coef(fit)))
    expect_gt(expected, 0)
    expect_equal(fit$dispersion, expected)
})

test_that("quasi-Poisson inversion respects the support and uses Poisson at dispersion one", {
    withr::local_seed(42)
    means <- c(0.1, 1.25, 1000, 6, 3, 0)
    dispersions <- c(0.25, 0.25, 1, 2, 1 - 1e-12, 0.25)
    ntime <- 30L
    uniforms <- matrix(runif(length(means) * (ntime + 1L)), nrow = length(means))
    expected <- matrix(0, nrow = length(means), ncol = ncol(uniforms))
    for (site in c(2, 4, 5)) {
        theta <- means[site] / sqrt(dispersions[site])
        lambda <- 1 - 1 / sqrt(dispersions[site])
        counts <- 0:200
        counts <- counts[theta + lambda * counts > 0]
        rate <- theta + lambda * counts
        masses <- exp(log(theta) + (counts - 1) * log(rate) - rate - lgamma(counts + 1))
        cumulative <- cumsum(masses / sum(masses))
        expected[site, ] <- vapply(uniforms[site, ], function(u) {
            counts[which(cumulative >= u)[1L]]
        }, numeric(1))
    }
    expected[3, ] <- qpois(uniforms[3, ], means[3])

    for (method in c("build_up", "chop_down")) {
        set.seed(42)
        sim <- glmstarma.sim(ntime, list(intercept = means), list(intercept = "inhomogeneous"),
                             family = vquasipoisson("identity", dispersion = dispersions,
                                                    sampling_method = method),
                             wlist = list(diag(length(means))), n_start = 1L,
                             control = list(return_burn_in = TRUE))
        expect_equal(sim$observations, expected, info = method)
        expect_error(
            glmstarma.sim(1, list(intercept = 2e6), list(intercept = "homogeneous"),
                          family = vquasipoisson("identity", dispersion = 2, sampling_method = method),
                          wlist = list(matrix(1)), n_start = 1L),
            "Could not resolve the generalized Poisson quantile within 1000000 counts."
        )
    }
})

test_that("negative binomial deviance uses the inverse dispersion and Poisson limit", {
    family <- vnegative.binomial()
    observations <- matrix(c(0, 0, 2, 4, 1, 3), nrow = 2)
    means <- matrix(c(0, 2, 3, 2, 1, 5), nrow = 2)
    poisson <- 2 * (dpois(observations, observations, log = TRUE) -
                    dpois(observations, means, log = TRUE))
    dispersion <- matrix(c(0, 0.5, 0.25, 0, 0.5, 1), nrow = 2)
    expected <- poisson
    positive <- dispersion > 0
    expected[positive] <- 2 * (
        dnbinom(observations[positive], size = 1 / dispersion[positive],
                mu = observations[positive], log = TRUE) -
        dnbinom(observations[positive], size = 1 / dispersion[positive],
                mu = means[positive], log = TRUE)
    )

    expect_equal(family$dev.resids(observations, means, dispersion), expected)
    expect_equal(family$dev.resids(observations, means, 0), poisson)
    expect_equal(family$dev.resids(observations, means, dispersion, ignore_dispersion = TRUE), poisson)

    size <- c(Inf, 2.5)
    fit <- glmstarma(observations, wlist = list(diag(2)),
                    family = vnegative.binomial(dispersion = c(0, 0.4)))
    deviance <- 2 * (dnbinom(observations, size = size, mu = observations, log = TRUE) -
                     dnbinom(observations, size = size, mu = fitted(fit), log = TRUE))
    expected_residuals <- sign(observations - fitted(fit)) * sqrt(deviance)
    expect_equal(residuals(fit, type = "deviance", ignore_dispersion = FALSE), expected_residuals)
})

test_that("quasi-Poisson variance uses all supplied dispersion values", {
    variance <- vquasipoisson()$variance
    means <- matrix(as.numeric(2:7), nrow = 2)
    by_site <- c(1, 4)
    by_time <- matrix(c(1, 4, 2, 3, 1.5, 2.5), nrow = 2)

    expect_equal(variance(means, 2), 2 * means)
    expect_equal(variance(means, by_site), means * by_site)
    expect_equal(variance(means, by_time), means * by_time)
    expect_identical(variance(means, by_time, ignore_dispersion = TRUE), means)
})

test_that("quasi-Poisson Pearson residuals use location and time dispersion", {
    ts <- matrix(c(2, 5, 4, 1, 3, 6, 5, 2, 3, 4,
                   3, 5, 7, 4, 2, 3, 4, 8, 4, 2), nrow = 2)
    wlist <- list(diag(2))
    for (dispersion in list(c(1, 4), matrix(seq_along(ts) / 10 + 1, nrow = 2))) {
        fit <- glmstarma(ts, wlist = wlist, family = vquasipoisson(dispersion = dispersion))
        means <- fitted(fit)
        expect_equal(residuals(fit, "pearson", ignore_dispersion = FALSE),
                     (ts - means) / sqrt(means * dispersion))
        expect_equal(residuals(fit, "pearson"), (ts - means) / sqrt(means))
    }

    fit <- dglmstarma(ts, model_dispersion = list(intercept = "inhomogeneous"),
                     wlist = wlist, family = vquasipoisson(),
                     control = list(max_fits = 1, print_progress = FALSE))
    means <- fitted(fit)
    dispersion <- fitted(fit, return_value = "dispersion")
    expect_false(isTRUE(all.equal(dispersion[1, ], dispersion[2, ])))
    expect_equal(residuals(fit, "pearson", ignore_dispersion = FALSE),
                 (ts - means) / sqrt(means * dispersion))
})

# test that vbinomial and vquasibinomial size is valid
testthat::skip_on_cran()
test_that("size parameter is valid (vbinomial)", {
    expect_error(vbinomial(size = -1))
    expect_error(vbinomial(size = 0))
    expect_error(vbinomial(size = 1.5))
    mat <- matrix(c(1, 1, 1, 1), nrow = 2)
    expect_error(vbinomial(size = mat))
    # correct cases
    expect_s3_class(vbinomial(size = 1), "stfamily")
    expect_s3_class(vbinomial(size = c(1, 2, 3)), "stfamily")
    expect_s3_class(vbinomial(size = 5), "stfamily")
})

testthat::skip_on_cran()
test_that("size parameter is valid (vbinomial)", {
    expect_error(vbinomial(size = -1))
    expect_error(vbinomial(size = 0))
    expect_error(vbinomial(size = 1.5))
    mat <- matrix(c(1, 1, 1, 1), nrow = 2)
    expect_error(vbinomial(size = mat))
    # correct cases
    expect_s3_class(vbinomial(size = 1), "stfamily")
    expect_s3_class(vbinomial(size = c(1, 2, 3)), "stfamily")
    expect_s3_class(vbinomial(size = 5), "stfamily")
})

# test that link is valid for the family
testthat::skip_on_cran()
test_that("link parameter is valid (vpoisson)", {
  expect_error(vpoisson(link = "invalid_link"))
  expect_error(vpoisson(link = c("log", "identity")))
  # valid case
  expect_s3_class(vpoisson(link = "log"), "stfamily")
  expect_s3_class(vpoisson(link = "identity"), "stfamily")
  expect_s3_class(vpoisson(link = "sqrt"), "stfamily")
  expect_s3_class(vpoisson(link = "softplus"), "stfamily")
})

testthat::skip_on_cran()
test_that("link parameter is valid (vquasipoisson)", {
  expect_error(vquasipoisson(link = "invalid_link"))
  expect_error(vquasipoisson(link = c("log", "identity")))
  # valid case
  expect_s3_class(vquasipoisson(link = "log"), "stfamily")
  expect_s3_class(vquasipoisson(link = "identity"), "stfamily")
  expect_s3_class(vquasipoisson(link = "sqrt"), "stfamily")
  expect_s3_class(vquasipoisson(link = "softplus"), "stfamily")
})

testthat::skip_on_cran()
test_that("link parameter is valid (vbinomial)", {
  expect_error(vbinomial(link = "invalid_link"))
  expect_error(vbinomial(link = c("softclipping", "identity")))
  # valid case
  expect_s3_class(vbinomial(link = "softclipping"), "stfamily")
  expect_s3_class(vbinomial(link = "identity"), "stfamily")
  expect_s3_class(vbinomial(link = "logit"), "stfamily")
  expect_s3_class(vbinomial(link = "probit"), "stfamily")
})

testthat::skip_on_cran()
test_that("link parameter is valid (vquasibinomial)", {
  expect_error(vquasibinomial(link = "invalid_link"))
  expect_error(vquasibinomial(link = c("softclipping", "identity")))
  # valid case
  expect_s3_class(vquasibinomial(link = "softclipping"), "stfamily")
  expect_s3_class(vquasibinomial(link = "identity"), "stfamily")
  expect_s3_class(vquasibinomial(link = "logit"), "stfamily")
  expect_s3_class(vquasibinomial(link = "probit"), "stfamily")
})

testthat::skip_on_cran()
test_that("link parameter is valid (vgamma)", {
  expect_error(vgamma(link = "invalid_link"))
  expect_error(vgamma(link = c("inverse", "log")))
  # valid case
  expect_s3_class(vgamma(link = "inverse"), "stfamily")
  expect_s3_class(vgamma(link = "log"), "stfamily")
  expect_s3_class(vgamma(link = "identity"), "stfamily")
})

testthat::skip_on_cran()
test_that("link parameter is valid (vinverse.gaussian)", {
  expect_error(vinverse.gaussian(link = "invalid_link"))
  expect_error(vinverse.gaussian(link = c("1/mu^2", "inverse")))
  # valid case
  expect_s3_class(vinverse.gaussian(link = "1/mu^2"), "stfamily")
  expect_s3_class(vinverse.gaussian(link = "inverse"), "stfamily")
  expect_s3_class(vinverse.gaussian(link = "identity"), "stfamily")
  expect_s3_class(vinverse.gaussian(link = "log"), "stfamily")
})

testthat::skip_on_cran()
test_that("link parameter is valid (vnormal)", {
  expect_error(vnormal(link = "invalid_link"))
  expect_error(vnormal(link = c("identity", "log")))
  # valid case
  expect_s3_class(vnormal(link = "identity"), "stfamily")
  expect_s3_class(vnormal(link = "log"), "stfamily")
  expect_s3_class(vnormal(link = "inverse"), "stfamily")
})


# test that dispersion is NULL or a (vector or matrix) of positive number
testthat::skip_on_cran()
test_that("dispersion parameter is valid (vquasipoisson)", {
  expect_error(vquasipoisson(dispersion = -1))
  expect_error(vquasipoisson(dispersion = 0))
  mat <- matrix(c(1, -0.5, 0.2, 1), nrow = 2)
  expect_error(vquasipoisson(dispersion = mat))
  mat[2, 1] <- NA
  expect_error(vquasipoisson(dispersion = mat))
  # valid case
  expect_s3_class(vquasipoisson(dispersion = c(1, 2, 3)), "stfamily")
  expect_s3_class(vquasipoisson(dispersion = matrix(c(1, 0.5, 0.5, 1), nrow = 2)), "stfamily")
  expect_s3_class(vquasipoisson(dispersion = 2), "stfamily")
  expect_s3_class(vquasipoisson(), "stfamily")
})

testthat::skip_on_cran()
test_that("dispersion parameter is valid (vnegative.binomial)", {
  expect_error(vnegative.binomial(dispersion = -1))
  expect_s3_class(vnegative.binomial(dispersion = 0), "stfamily") # Allowed as this results in the Poisson distribution
  mat <- matrix(c(1, -0.5, 0.2, 1), nrow = 2)
  expect_error(vnegative.binomial(dispersion = mat))
  mat[2, 1] <- NA
  expect_error(vnegative.binomial(dispersion = mat))
  # valid case
  expect_s3_class(vnegative.binomial(dispersion = c(1, 2, 3)), "stfamily")
  expect_s3_class(vnegative.binomial(dispersion = matrix(c(1, 0.5, 0.5, 1), nrow = 2)), "stfamily")
  expect_s3_class(vnegative.binomial(dispersion = 2), "stfamily")
  expect_s3_class(vnegative.binomial(), "stfamily")
})

# warning if dispersion > size
testthat::skip_on_cran()
test_that("dispersion parameter is valid (vquasibinomial)", {
  expect_error(vquasibinomial(dispersion = -1))
  expect_error(vquasibinomial(dispersion = 0))
  mat <- matrix(c(1, -0.5, 0.2, 1), nrow = 2)
  expect_error(vquasibinomial(dispersion = mat))
  mat[2, 1] <- NA
  expect_error(vquasibinomial(dispersion = mat))
  # valid case
  expect_s3_class(vquasibinomial(dispersion = c(1, 2, 3), size = 5), "stfamily")
  expect_s3_class(vquasibinomial(dispersion = matrix(c(1, 0.5, 0.5, 1), nrow = 2), size = 5), "stfamily")
  expect_s3_class(vquasibinomial(dispersion = 2, size = 5), "stfamily")
  expect_s3_class(vquasibinomial(), "stfamily")
  expect_s3_class(vquasibinomial(dispersion = c(1,2,3), size = c(3,4,5)), "stfamily")
  expect_s3_class(vquasibinomial(dispersion = matrix(c(1.5,0.5,0.5,1), nrow=2), size = c(3,4)), "stfamily")
  # warning case
  expect_warning(out <- vquasibinomial(dispersion = 5, size = 3))
  expect_s3_class(out, "stfamily")
  expect_warning(out <- vquasibinomial(dispersion = c(2,3,4), size = c(3,2,1)))
  expect_s3_class(out, "stfamily")
  expect_warning(out <- vquasibinomial(dispersion = matrix(c(2,0.5,0.5,2), nrow=2), size = c(3, 1)))
  expect_s3_class(out, "stfamily")
  #error when dismatch between size and dispersion
  expect_error(vquasibinomial(dispersion = c(1,2), size = 3:5))
  expect_error(vquasibinomial(dispersion = matrix(c(1,0.5,0.5,1), nrow=2), size = c(3,4,5)))  
})

testthat::skip_on_cran()
test_that("dispersion parameter is valid (vgamma)", {
  expect_error(vgamma(dispersion = -1))
  expect_error(vgamma(dispersion = 0))
  mat <- matrix(c(1, -0.5, 0.2, 1), nrow = 2)
  expect_error(vgamma(dispersion = mat))
  mat[2, 1] <- NA
  expect_error(vgamma(dispersion = mat))
  # valid case
  expect_s3_class(vgamma(dispersion = c(1, 2, 3)), "stfamily")
  expect_s3_class(vgamma(dispersion = matrix(c(1, 0.5, 0.5, 1), nrow = 2)), "stfamily")
  expect_s3_class(vgamma(dispersion = 2), "stfamily")
  expect_s3_class(vgamma(), "stfamily")
})

testthat::skip_on_cran()
test_that("dispersion parameter is valid (vinverse.gaussian)", {
  expect_error(vinverse.gaussian(dispersion = -1))
  expect_error(vinverse.gaussian(dispersion = 0))
  mat <- matrix(c(1, -0.5, 0.2, 1), nrow = 2)
  expect_error(vinverse.gaussian(dispersion = mat))
  mat[2, 1] <- NA
  expect_error(vinverse.gaussian(dispersion = mat))
  # valid case
  expect_s3_class(vinverse.gaussian(dispersion = c(1, 2, 3)), "stfamily")
  expect_s3_class(vinverse.gaussian(dispersion = matrix(c(1, 0.5, 0.5, 1), nrow = 2)), "stfamily")
  expect_s3_class(vinverse.gaussian(dispersion = 2), "stfamily")
  expect_s3_class(vinverse.gaussian(), "stfamily")
})

testthat::skip_on_cran()
test_that("dispersion parameter is valid (vnormal)", {
  expect_error(vnormal(dispersion = -1))
  expect_error(vnormal(dispersion = 0))
  mat <- matrix(c(1, -0.5, 0.2, 1), nrow = 2)
  expect_error(vnormal(dispersion = mat))
  mat[2, 1] <- NA
  expect_error(vnormal(dispersion = mat))
  # valid case
  expect_s3_class(vnormal(dispersion = c(1, 2, 3)), "stfamily")
  expect_s3_class(vnormal(dispersion = matrix(c(1, 0.5, 0.5, 1), nrow = 2)), "stfamily")
  expect_s3_class(vnormal(dispersion = 2), "stfamily")
  expect_s3_class(vnormal(), "stfamily")
})

# test that const is valid for the family
testthat::skip_on_cran()
test_that("const parameter is valid (quasi)-poisson", {
  expect_error(vpoisson(const = -1, link = "log"))
  expect_error(vquasipoisson(const = -1, link = "log"))
  expect_error(vpoisson(const = -1, link = "softplus"))
  expect_error(vquasipoisson(const = -1, link = "softplus"))
  expect_error(vpoisson(const = 0, link = "log"))
  expect_error(vquasipoisson(const = 0, link = "log"))
  expect_error(vpoisson(const = 0, link = "softplus"))
  expect_error(vquasipoisson(const = 0, link = "softplus"))
  expect_error(vpoisson(const = NA, link = "log"))
  expect_error(vquasipoisson(const = NA, link = "log"))
  expect_error(vpoisson(const = NA, link = "softplus"))
  expect_error(vquasipoisson(const = NA, link = "softplus"))
  expect_error(vpoisson(const = 1:2, link = "log"))
  expect_error(vquasipoisson(const = 1:2, link = "log"))
  expect_error(vpoisson(const = 1:2, link = "softplus"))
  expect_error(vquasipoisson(const = 1:2, link = "softplus"))
  expect_error(vpoisson(const = "a", link = "log"))
  expect_error(vquasipoisson(const = "a", link = "log"))
  expect_error(vpoisson(const = "a", link = "softplus"))
  expect_error(vquasipoisson(const = "a", link = "softplus"))

  # valid case
  expect_s3_class(vpoisson(const = 1, link = "log"), "stfamily")
  expect_s3_class(vquasipoisson(const = 1, link = "log"), "stfamily")
  expect_s3_class(vpoisson(const = 1, link = "softplus"), "stfamily")
  expect_s3_class(vquasipoisson(const = 1, link = "softplus"), "stfamily")
  expect_s3_class(vpoisson(const = 0.1, link = "log"), "stfamily")
  expect_s3_class(vquasipoisson(const = 0.1, link = "log"), "stfamily")
  expect_s3_class(vpoisson(const = 0.1, link = "softplus"), "stfamily")
  expect_s3_class(vquasipoisson(const = 0.1, link = "softplus"), "stfamily")
  expect_s3_class(vpoisson(link = "log"), "stfamily")
  expect_s3_class(vquasipoisson(link = "log"), "stfamily")
  expect_s3_class(vpoisson(link = "softplus"), "stfamily")
  expect_s3_class(vquasipoisson(link = "softplus"), "stfamily")

  expect_s3_class(vpoisson(const = 0, link = "identity"), "stfamily")
  expect_s3_class(vquasipoisson(const = 0, link = "identity"), "stfamily")
  expect_s3_class(vpoisson(const = 0, link = "sqrt"), "stfamily")
  expect_s3_class(vquasipoisson(const = 0, link = "sqrt"), "stfamily")
})

testthat::skip_on_cran()
test_that("const parameter is valid (quasi)-binomial", {
  expect_error(vbinomial(const = -1, link = "softclipping"))
  expect_error(vbinomial(const = -1, link = "softclipping"))
  expect_error(vquasibinomial(const = -1, link = "softclipping"))
  expect_error(vbinomial(const = 0, link = "softclipping"))
  expect_error(vquasibinomial(const = 0, link = "softclipping"))
  expect_error(vbinomial(const = NA, link = "softclipping"))
  expect_error(vquasibinomial(const = NA, link = "softclipping"))
  expect_error(vbinomial(const = 1:2, link = "softclipping"))
  expect_error(vquasibinomial(const = 1:2, link = "softclipping"))
  expect_error(vbinomial(const = "a", link = "softclipping"))
  expect_error(vquasibinomial(const = "a", link = "softclipping"))
  # valid case
  expect_s3_class(vbinomial(const = 1, link = "softclipping"), "stfamily")
  expect_s3_class(vquasibinomial(const = 1, link = "softclipping"), "stfamily")
  expect_s3_class(vbinomial(const = 1, link = "softclipping"), "stfamily")
  expect_s3_class(vquasibinomial(const = 1, link = "softclipping"), "stfamily")
  expect_s3_class(vbinomial(const = 0.1, link = "softclipping"), "stfamily")
  expect_s3_class(vquasibinomial(const = 0.1, link = "softclipping"), "stfamily")
  expect_s3_class(vbinomial(const = 0.1, link = "softclipping"), "stfamily")
  expect_s3_class(vquasibinomial(const = 0.1, link = "softclipping"), "stfamily")
  expect_s3_class(vbinomial(link = "softclipping"), "stfamily")
  expect_s3_class(vquasibinomial(link = "softclipping"), "stfamily")
  expect_s3_class(vbinomial(link = "softclipping"), "stfamily")
  expect_s3_class(vquasibinomial(link = "softclipping"), "stfamily")
  expect_s3_class(vbinomial(const = 0, link = "identity"), "stfamily")
  expect_s3_class(vquasibinomial(const = 0, link = "identity"), "stfamily")
  expect_s3_class(vbinomial(const = 0, link = "logit"), "stfamily")
  expect_s3_class(vquasibinomial(const = 0, link = "logit"), "stfamily")
})

# test that copula object can be created
testthat::skip_on_cran()
test_that("copula specification is valid", {
  expect_error(vpoisson(copula = "invalid_copula"))
  expect_error(vquasipoisson(copula = "invalid_copula"))
  expect_error(vnegative.binomial(copula = "invalid_copula"))
  expect_error(vbinomial(copula = "invalid_copula"))
  expect_error(vquasibinomial(copula = "invalid_copula"))
  expect_error(vgamma(copula = "invalid_copula"))
  expect_error(vinverse.gaussian(copula = "invalid_copula"))
  expect_error(vnormal(copula = "invalid_copula"))

  expect_error(vpoisson(copula = "normal"))
  expect_error(vquasipoisson(copula = "normal"))
  expect_error(vnegative.binomial(copula = "normal"))
  expect_error(vbinomial(copula = "normal"))
  expect_error(vquasibinomial(copula = "normal"))
  expect_error(vgamma(copula = "normal"))
  expect_error(vinverse.gaussian(copula = "normal"))
  expect_error(vnormal(copula = "normal"))

  expect_error(vpoisson(copula = "normal", copula_param = NA))
  expect_error(vquasipoisson(copula = "normal", copula_param = NA))
  expect_error(vnegative.binomial(copula = "normal", copula_param = NA))
  expect_error(vbinomial(copula = "normal", copula_param = NA))
  expect_error(vquasibinomial(copula = "normal", copula_param = NA))
  expect_error(vgamma(copula = "normal", copula_param = NA))
  expect_error(vinverse.gaussian(copula = "normal", copula_param = NA))
  expect_error(vnormal(copula = "normal", copula_param = NA))
  
  expect_error(vpoisson(copula = "normal", copula_param = -1))
  expect_error(vquasipoisson(copula = "normal", copula_param = -1))
  expect_error(vnegative.binomial(copula = "normal", copula_param = -1))
  expect_error(vbinomial(copula = "normal", copula_param = -1))
  expect_error(vquasibinomial(copula = "normal", copula_param = -1))
  expect_error(vgamma(copula = "normal", copula_param = -1))
  expect_error(vinverse.gaussian(copula = "normal", copula_param = -1))
  expect_error(vnormal(copula = "normal", copula_param = -1))

  expect_error(vpoisson(copula = "normal", copula_param = 1:2))
  expect_error(vquasipoisson(copula = "normal", copula_param = 1:2))
  expect_error(vnegative.binomial(copula = "normal", copula_param = 1:2))
  expect_error(vbinomial(copula = "normal", copula_param = 1:2))
  expect_error(vquasibinomial(copula = "normal", copula_param = 1:2))
  expect_error(vgamma(copula = "normal", copula_param = 1:2))
  expect_error(vinverse.gaussian(copula = "normal", copula_param = 1:2))
  expect_error(vnormal(copula = "normal", copula_param = 1:2))


  # valid case
  expect_s3_class(vpoisson(copula = "normal", copula_param = 1), "stfamily")
  expect_s3_class(vquasipoisson(copula = "normal", copula_param = 1), "stfamily")
  expect_s3_class(vnegative.binomial(copula = "normal", copula_param = 1), "stfamily")
  expect_s3_class(vbinomial(copula = "normal", copula_param = 1), "stfamily")
  expect_s3_class(vquasibinomial(copula = "normal", copula_param = 1), "stfamily")
  expect_s3_class(vgamma(copula = "normal", copula_param = 1), "stfamily")
  expect_s3_class(vinverse.gaussian(copula = "normal", copula_param = 1), "stfamily")
  expect_s3_class(vnormal(copula = "normal", copula_param = 1), "stfamily")
  expect_s3_class(vpoisson(copula = "t", copula_param = 1), "stfamily")
  expect_s3_class(vquasipoisson(copula = "t", copula_param = 1), "stfamily")
  expect_s3_class(vnegative.binomial(copula = "t", copula_param = 1), "stfamily")
  expect_s3_class(vbinomial(copula = "t", copula_param = 1), "stfamily")
  expect_s3_class(vquasibinomial(copula = "t", copula_param = 1), "stfamily")
  expect_s3_class(vgamma(copula = "t", copula_param = 1), "stfamily")
  expect_s3_class(vinverse.gaussian(copula = "t", copula_param = 1), "stfamily")
  expect_s3_class(vnormal(copula = "t", copula_param = 1), "stfamily")
  expect_s3_class(vpoisson(copula = "clayton", copula_param = 1), "stfamily")
  expect_s3_class(vquasipoisson(copula = "clayton", copula_param = 1), "stfamily")
  expect_s3_class(vnegative.binomial(copula = "clayton", copula_param = 1), "stfamily")
  expect_s3_class(vbinomial(copula = "clayton", copula_param = 1), "stfamily")
  expect_s3_class(vquasibinomial(copula = "clayton", copula_param = 1), "stfamily")
  expect_s3_class(vgamma(copula = "clayton", copula_param = 1), "stfamily")
  expect_s3_class(vinverse.gaussian(copula = "clayton", copula_param = 1), "stfamily")
  expect_s3_class(vnormal(copula = "clayton", copula_param = 1), "stfamily")
  expect_s3_class(vpoisson(copula = "frank", copula_param = 1), "stfamily")
  expect_s3_class(vquasipoisson(copula = "frank", copula_param = 1), "stfamily")
  expect_s3_class(vnegative.binomial(copula = "frank", copula_param = 1), "stfamily")
  expect_s3_class(vbinomial(copula = "frank", copula_param = 1), "stfamily")
  expect_s3_class(vquasibinomial(copula = "frank", copula_param = 1), "stfamily")
  expect_s3_class(vgamma(copula = "frank", copula_param = 1), "stfamily")
  expect_s3_class(vinverse.gaussian(copula = "frank", copula_param = 1), "stfamily")
  expect_s3_class(vnormal(copula = "frank", copula_param = 1), "stfamily")
  expect_s3_class(vpoisson(copula = "gumbel", copula_param = 1), "stfamily")
  expect_s3_class(vquasipoisson(copula = "gumbel", copula_param = 1), "stfamily")
  expect_s3_class(vnegative.binomial(copula = "gumbel", copula_param = 1), "stfamily")
  expect_s3_class(vbinomial(copula = "gumbel", copula_param = 1), "stfamily")
  expect_s3_class(vquasibinomial(copula = "gumbel", copula_param = 1), "stfamily")
  expect_s3_class(vgamma(copula = "gumbel", copula_param = 1), "stfamily")
  expect_s3_class(vinverse.gaussian(copula = "gumbel", copula_param = 1), "stfamily")
  expect_s3_class(vnormal(copula = "gumbel", copula_param = 1), "stfamily")
  expect_s3_class(vpoisson(copula = "joe", copula_param = 1), "stfamily")
  expect_s3_class(vquasipoisson(copula = "joe", copula_param = 1), "stfamily")
  expect_s3_class(vnegative.binomial(copula = "joe", copula_param = 1), "stfamily")
  expect_s3_class(vbinomial(copula = "joe", copula_param = 1), "stfamily")
  expect_s3_class(vquasibinomial(copula = "joe", copula_param = 1), "stfamily")
  expect_s3_class(vgamma(copula = "joe", copula_param = 1), "stfamily")
  expect_s3_class(vinverse.gaussian(copula = "joe", copula_param = 1), "stfamily")
  expect_s3_class(vnormal(copula = "joe", copula_param = 1), "stfamily")
  expect_s3_class(vpoisson(), "stfamily")
  expect_s3_class(vquasipoisson(), "stfamily")
  expect_s3_class(vnegative.binomial(), "stfamily")
  expect_s3_class(vbinomial(), "stfamily")
  expect_s3_class(vquasibinomial(), "stfamily")
  expect_s3_class(vgamma(), "stfamily")
  expect_s3_class(vinverse.gaussian(), "stfamily")
  expect_s3_class(vnormal(), "stfamily")
})


# test that all sampling methods are valid
testthat::skip_on_cran()
test_that("sampling method is valid (vpoisson)", {
  expect_error(vpoisson(sampling_method = "invalid_method"))
  # valid case
  expect_s3_class(vpoisson(sampling_method = "inversion"), "stfamily")
  expect_s3_class(vpoisson(sampling_method = "poisson_process"), "stfamily")
})
test_that("sampling method is valid (vquasipoisson)", {
  expect_error(vquasipoisson(sampling_method = "invalid_method"))
  # valid case
  expect_s3_class(vquasipoisson(sampling_method = "build_up"), "stfamily")
  expect_s3_class(vquasipoisson(sampling_method = "chop_down"), "stfamily")
  expect_s3_class(vquasipoisson(sampling_method = "branching"), "stfamily")
  expect_s3_class(vquasipoisson(sampling_method = "negbin"), "stfamily")
  # warning case
  expect_warning(out <- vquasipoisson(sampling_method = "negbin", dispersion = 0.5))
  expect_s3_class(out, "stfamily")
  expect_error(vquasipoisson(sampling_method = "branching", dispersion = 0.5),
               "branching.*dispersion.*at least 1")
})

# test that all variance functions work
testthat::skip_on_cran()
test_that("variance functions method work", {
  x <- vpoisson()
  expect_equal(x$variance(2, 1), 2)

  x <- vquasipoisson(dispersion = 2)
  expect_equal(x$variance(2, 2), 4)

  x <- vnegative.binomial(dispersion = 2)
  expect_equal(x$variance(2, 2), 10)

  x <- vbinomial(size = 4)
  expect_equal(x$variance(2, 2), 1)
  x <- vquasibinomial(size = 4, dispersion = 2)
  expect_equal(x$variance(2, 2), 2)
  
  x <- vgamma(dispersion = 2)
  expect_equal(x$variance(2, 2), 8)

  x <- vinverse.gaussian(dispersion = 2)
  expect_equal(x$variance(2, 2), 16)

  x <- vnormal(dispersion = 2)
  expect_equal(x$variance(2, 2), 2)
  expect_equal(x$variance(2, 2, TRUE), 1)
  expect_equal(x$variance(matrix(2, 1, 1), 2, TRUE)[1, 1], 1)

})

# test that all dev.resids functions work
testthat::skip_on_cran()
test_that("dev.resids functions method work", {
  x <- vpoisson()
  print(x)
  expect_equal(x$dev.resids(2, 1, 1), 2 * (2 * log(2) - 1))

  x <- vquasipoisson(dispersion = 2)
  expect_equal(x$dev.resids(2, 1, 2), (2 * log(2) - 1))
  expect_equal(x$dev.resids(2, 1, 2, TRUE), 2 * (2 * log(2) - 1))

  x <- vnegative.binomial(dispersion = 2)
  expect_equal(x$dev.resids(1, 2, 2), 2 * (log(0.5) - 1.5 * log(0.6)))

  x <- vbinomial(size = 4)
  expect_equal(x$dev.resids(0, 2, 2), 8 * log(2))

  x <- vquasibinomial(size = 4, dispersion = 2)
  expect_equal(x$dev.resids(0, 2, 2), 4 * log(2))
  expect_equal(x$dev.resids(0, 2, 2, TRUE), 8 * log(2))

  x <- vgamma(dispersion = 2)
  expect_equal(x$dev.resids(2, 1, 2), -1 * (log(2) - 1))
  expect_equal(x$dev.resids(2, 1, 2, TRUE), -2 * (log(2) - 1))

  x <- vinverse.gaussian(dispersion = 2)
  expect_equal(x$dev.resids(2, 1, 2), 0.25)
  expect_equal(x$dev.resids(2, 1, 2, TRUE), 0.5)

  x <- vnormal(dispersion = 2)
  expect_equal(x$dev.resids(2, 1, 2), 0.5)
  expect_equal(x$dev.resids(2, 1, 2, TRUE), 1)
})




# sampling tests within C++
testthat::skip_on_cran()
test_that("sampling and fitting works (vpoisson)", {
  set.seed(42)
  n_obs <- 200L
  W <- generateW("rectangle", 100, 2, 10)
  model_orders <- list(intercept = "homogeneous", past_obs = 2, past_mean = 1)
  parameter <- list(intercept = 0.5, past_obs = matrix(c(0.3, 0.2, 0.05), nrow = 3), 
                    past_mean = matrix(c(0.1, 0.05), nrow = 2))

  # log-link
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vpoisson("log", sampling_method = "inversion"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vpoisson("log", sampling_method = "poisson_process"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vpoisson("log", copula = "frank", copula_param = 2, sampling_method = "inversion"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vpoisson("log", copula = "frank", copula_param = 2, sampling_method = "poisson_process"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  fit <- glmstarma(sim$observations, model_orders, W, family = vpoisson("log"), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")

  # identity-link
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vpoisson("identity", sampling_method = "inversion"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vpoisson("identity", sampling_method = "poisson_process"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))

  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vpoisson("identity", copula = "frank", copula_param = 2, sampling_method = "inversion"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vpoisson("identity", copula = "frank", copula_param = 2, sampling_method = "poisson_process"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  fit <- glmstarma(sim$observations, model_orders, W, family = vpoisson("identity"), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")

 # root link
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vpoisson("sqrt", sampling_method = "inversion"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vpoisson("sqrt", sampling_method = "poisson_process"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))

  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vpoisson("sqrt", copula = "frank", copula_param = 2, sampling_method = "inversion"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vpoisson("sqrt", copula = "frank", copula_param = 2, sampling_method = "poisson_process"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  fit <- glmstarma(sim$observations, model_orders, W, family = vpoisson("sqrt"), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")

  # softplus link
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vpoisson("softplus", const = 2, sampling_method = "inversion"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vpoisson("softplus", const = 2, sampling_method = "poisson_process"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))

  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vpoisson("softplus", const = 2, copula = "frank", copula_param = 2, sampling_method = "inversion"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vpoisson("softplus", const = 2, copula = "frank", copula_param = 2, sampling_method = "poisson_process"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  fit <- glmstarma(sim$observations, model_orders, W, family = vpoisson("softplus", const = 2), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
})



testthat::skip_on_cran()
test_that("sampling and fitting works (vquasipoisson)", {
  set.seed(42)
  n_obs <- 200L
  W <- generateW("rectangle", 100, 2, 10)
  model_orders <- list(intercept = "homogeneous", past_obs = 2, past_mean = 1)
  model_orders_dispersion <- list(intercept = "homogeneous", past_obs = 1)
  parameter <- list(intercept = 0.5, past_obs = matrix(c(0.3, 0.2, 0.05), nrow = 3), 
                    past_mean = matrix(c(0.1, 0.05), nrow = 2))
  parameter_dispersion <- list(intercept = 1, past_obs = matrix(c(0.3, 0.2), nrow = 2))
  
  # log-link
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("log", dispersion = matrix(2, nrow = 100, ncol = n_obs))))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("log", dispersion = 2, sampling_method = "build_up"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("log", dispersion = 2, sampling_method = "chop_down"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("log", dispersion = 2, sampling_method = "branching"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("log", dispersion = 2, sampling_method = "negbin"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))

  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("log", dispersion = matrix(2, nrow = 100, ncol = n_obs), copula = "frank", copula_param = 2)))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("log", dispersion = 2, copula = "frank", copula_param = 2, sampling_method = "build_up"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("log", dispersion = 2, copula = "frank", copula_param = 2, sampling_method = "chop_down"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  expect_error(vquasipoisson("log", dispersion = 2, copula = "frank", copula_param = 2,
                             sampling_method = "branching"), "branching.*copula")
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("log", dispersion = 2, copula = "frank", copula_param = 2, sampling_method = "negbin"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))

  fit <- glmstarma(sim$observations, model_orders, W, family = vquasipoisson("log"), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vquasipoisson("log"), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")

  sim <- dglmstarma.sim(n_obs, parameter, parameter_dispersion, model_orders, 
              model_orders_dispersion, family = vquasipoisson("log"),
              wlist = W, pseudo_observations = "deviance")
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- dglmstarma.sim(n_obs, parameter, parameter_dispersion, model_orders, 
              model_orders_dispersion, family = vquasipoisson("log", copula = "frank", copula_param = 2),
              wlist = W, pseudo_observations = "deviance")
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))



  # identity-link
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("identity", dispersion = 2, sampling_method = "build_up"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("identity", dispersion = 2, sampling_method = "chop_down"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("identity", dispersion = 2, sampling_method = "branching"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("identity", dispersion = 2, sampling_method = "negbin"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))



  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("identity", dispersion = 2, copula = "frank", copula_param = 2, sampling_method = "build_up"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("identity", dispersion = 2, copula = "frank", copula_param = 2, sampling_method = "chop_down"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  expect_error(vquasipoisson("identity", dispersion = 2, copula = "frank", copula_param = 2,
                             sampling_method = "branching"), "branching.*copula")
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("identity", dispersion = 2, copula = "frank", copula_param = 2, sampling_method = "negbin"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  fit <- glmstarma(sim$observations, model_orders, W, family = vquasipoisson("identity"), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vquasipoisson("identity"), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")

 # root link
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("sqrt", dispersion = 2, sampling_method = "build_up"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("sqrt", dispersion = 2, sampling_method = "chop_down"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("sqrt", dispersion = 2, sampling_method = "branching"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("sqrt", dispersion = 2, sampling_method = "negbin"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))


  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("sqrt", dispersion = 2, copula = "frank", copula_param = 2, sampling_method = "build_up"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("sqrt", dispersion = 2, copula = "frank", copula_param = 2, sampling_method = "chop_down"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  expect_error(vquasipoisson("sqrt", dispersion = 2, copula = "frank", copula_param = 2,
                             sampling_method = "branching"), "branching.*copula")
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("sqrt", dispersion = 2, copula = "frank", copula_param = 2, sampling_method = "negbin"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))

  fit <- glmstarma(sim$observations, model_orders, W, family = vquasipoisson("sqrt"), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vquasipoisson("sqrt"), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")


  # softplus link
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("softplus", dispersion = 2, const = 2, sampling_method = "build_up"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("softplus", dispersion = 2, const = 2, sampling_method = "chop_down"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("softplus", dispersion = 2, const = 2, sampling_method = "branching"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("softplus", dispersion = 2, const = 2, sampling_method = "negbin"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))

  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("softplus", dispersion = 2, const = 2, copula = "frank", copula_param = 2, sampling_method = "build_up"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("softplus", dispersion = 2, const = 2, copula = "frank", copula_param = 2, sampling_method = "chop_down"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  expect_error(vquasipoisson("softplus", dispersion = 2, const = 2, copula = "frank",
                             copula_param = 2, sampling_method = "branching"), "branching.*copula")
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasipoisson("softplus", dispersion = 2, const = 2, copula = "frank", copula_param = 2, sampling_method = "negbin"))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))

  fit <- glmstarma(sim$observations, model_orders, W, family = vquasipoisson("softplus", const = 2), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vquasipoisson("softplus", const = 2), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
})





testthat::skip_on_cran()
test_that("sampling works (vnegative.binomial)", {
  set.seed(42)
  n_obs <- 200L
  W <- generateW("rectangle", 100, 2, 10)
  model_orders <- list(intercept = "homogeneous", past_obs = 2, past_mean = 1)
  model_orders_dispersion <- list(intercept = "homogeneous", past_obs = 1)
  parameter <- list(intercept = 0.5, past_obs = matrix(c(0.3, 0.2, 0.05), nrow = 3), 
                    past_mean = matrix(c(0.1, 0.05), nrow = 2))
  parameter_dispersion <- list(intercept = 1, past_obs = matrix(c(0.3, 0.2), nrow = 2))
  
  # log-link
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vnegative.binomial("log", dispersion = matrix(2, nrow = 100, ncol = n_obs))))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vnegative.binomial("log", dispersion = 0))
  expect_true(is.list(sim))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vnegative.binomial("log", dispersion = 2))
  expect_true(is.list(sim))
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vnegative.binomial("log", dispersion = matrix(2, nrow = 100, ncol = n_obs), copula = "frank", copula_param = 2)))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vnegative.binomial("log", dispersion = 0, copula = "frank", copula_param = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vnegative.binomial("log", dispersion = 2, copula = "frank", copula_param = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  fit <- glmstarma(sim$observations, model_orders, W, family = vnegative.binomial("log"), control = list(dispersion_est_type = "deviance"))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vnegative.binomial("log"), control = list(dispersion_est_type = "pearson"))
  expect_s3_class(fit, "glmstarma")

  sim <- dglmstarma.sim(n_obs, parameter, parameter_dispersion, model_orders, 
              model_orders_dispersion, family = vnegative.binomial("log"),
              wlist = W, pseudo_observations = "deviance")
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- dglmstarma.sim(n_obs, parameter, parameter_dispersion, model_orders, 
              model_orders_dispersion, family = vnegative.binomial("log", copula = "frank", copula_param = 2),
              wlist = W, pseudo_observations = "deviance")
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))

  # identity-link
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vnegative.binomial("identity", dispersion = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vnegative.binomial("identity", dispersion = 2, copula = "frank", copula_param = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  fit <- glmstarma(sim$observations, model_orders, W, family = vnegative.binomial("identity"), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vnegative.binomial("identity"), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")


 # root link
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vnegative.binomial("sqrt", dispersion = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vnegative.binomial("sqrt", dispersion = 2, copula = "frank", copula_param = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))

  fit <- glmstarma(sim$observations, model_orders, W, family = vnegative.binomial("sqrt"), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vnegative.binomial("sqrt"), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")

  # softplus link
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vnegative.binomial("softplus", dispersion = 2, const = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vnegative.binomial("softplus", dispersion = 2, const = 2, copula = "frank", copula_param = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  fit <- glmstarma(sim$observations, model_orders, W, family = vnegative.binomial("softplus", const = 2), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vnegative.binomial("softplus", const = 2), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
})




testthat::skip_on_cran()
test_that("sampling works (vbinomial)", {
  set.seed(42)
  n_obs <- 200L
  W <- generateW("rectangle", 100, 2, 10)
  model_orders <- list(intercept = "homogeneous", past_obs = 2, past_mean = 1)
  model_orders_dispersion <- list(intercept = "homogeneous", past_obs = 1)
  parameter <- list(intercept = 0.5, past_obs = matrix(c(0.3, 0.2, 0.05), nrow = 3), 
                    past_mean = matrix(c(0.1, 0.05), nrow = 2))
  parameter_dispersion <- list(intercept = 1, past_obs = matrix(c(0.3, 0.2), nrow = 2))
  
  # softclipping-link
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vbinomial("softclipping", size = 10, const = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vbinomial("softclipping", size = 10, const = 2, copula = "frank", copula_param = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  fit <- glmstarma(sim$observations, model_orders, W, family = vbinomial("softclipping", const = 2, size = 10), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vbinomial("softclipping", const = 2, size = 10), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")

  # identity-link
  parameter_identity <- list(intercept = 0.2, past_obs = matrix(c(0.3, 0.2, 0.05), nrow = 3), 
                    past_mean = matrix(c(0.1, 0.05), nrow = 2))
  
  sim <- glmstarma.sim(n_obs, parameter_identity, model_orders, W, family = vbinomial("identity", size = 10))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter_identity, model_orders, W, family = vbinomial("identity", size = 10, copula = "frank", copula_param = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  fit <- glmstarma(sim$observations, model_orders, W, family = vbinomial("identity", size = 10), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vbinomial("identity", size = 10), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")

 # logit link
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vbinomial("logit", size = 10))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vbinomial("logit", size = 10, copula = "frank", copula_param = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  fit <- glmstarma(sim$observations, model_orders, W, family = vbinomial("logit", size = 10), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vbinomial("logit", size = 10), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")

  # probit link
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vbinomial("probit", size = 10))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vbinomial("probit", size = 10, copula = "frank", copula_param = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  fit <- glmstarma(sim$observations, model_orders, W, family = vbinomial("probit", size = 10), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vbinomial("probit", size = 10), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
})





testthat::skip_on_cran()
test_that("sampling and fitting works (vquasibinomial)", {
  set.seed(42)
  n_obs <- 200L
  W <- generateW("rectangle", 100, 2, 10)
  model_orders <- list(intercept = "homogeneous", past_obs = 2, past_mean = 1)
  model_orders_dispersion <- list(intercept = "homogeneous", past_obs = 1)
  parameter <- list(intercept = 0.5, past_obs = matrix(c(0.3, 0.2, 0.05), nrow = 3), 
                    past_mean = matrix(c(0.1, 0.05), nrow = 2))
  parameter_dispersion <- list(intercept = log(2), past_obs = matrix(c(0.02, 0.01), nrow = 2))
  
  # softclipping-link
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasibinomial("softclipping", size = 10, dispersion = matrix(2, nrow = 100, ncol = n_obs))))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasibinomial("softclipping", size = 10, dispersion = 2, const = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasibinomial("log", size = 10,dispersion = matrix(2, nrow = 100, ncol = n_obs), copula = "frank", copula_param = 2)))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasibinomial("softclipping", size = 10, dispersion = 2, const = 2, copula = "frank", copula_param = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))

  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasibinomial("softclipping", size = 10, dispersion = 0.9, const = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasibinomial("softclipping", size = 10, dispersion = 0.9, const = 2, copula = "frank", copula_param = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))

  fit <- glmstarma(sim$observations, model_orders, W, family = vquasibinomial("softclipping", const = 2, size = 10), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vquasibinomial("softclipping", const = 2, size = 10), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")

  sim <- dglmstarma.sim(n_obs, parameter, parameter_dispersion, model_orders, 
              model_orders_dispersion, family = vquasibinomial("softclipping", size = 10, const = 2),
              wlist = W, pseudo_observations = "deviance")
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- dglmstarma.sim(n_obs, parameter, parameter_dispersion, model_orders, 
              model_orders_dispersion, family = vquasibinomial("softclipping", size = 10, const = 2, copula = "frank", copula_param = 2),
              wlist = W, pseudo_observations = "deviance")
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))


  # identity-link
  parameter_identity <- list(intercept = 0.2, past_obs = matrix(c(0.3, 0.2, 0.05), nrow = 3), 
                    past_mean = matrix(c(0.1, 0.05), nrow = 2))
  sim <- glmstarma.sim(n_obs, parameter_identity, model_orders, W, family = vquasibinomial("identity", size = 10, dispersion = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter_identity, model_orders, W, family = vquasibinomial("identity", size = 10, dispersion = 2, copula = "frank", copula_param = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  fit <- glmstarma(sim$observations, model_orders, W, family = vquasibinomial("identity", size = 10), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vquasibinomial("identity", size = 10), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")


 # root link
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasibinomial("logit", size = 10, dispersion = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasibinomial("logit", size = 10, dispersion = 2, copula = "frank", copula_param = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))

  fit <- glmstarma(sim$observations, model_orders, W, family = vquasibinomial("logit", size = 10), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vquasibinomial("logit", size = 10), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")

  # softplus link
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasibinomial("probit", size = 10, dispersion = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vquasibinomial("probit", size = 10, dispersion = 2, copula = "frank", copula_param = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  fit <- glmstarma(sim$observations, model_orders, W, family = vquasibinomial("probit", size = 10), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vquasibinomial("probit", size = 10), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")

})



testthat::skip_on_cran()
test_that("sampling and fitting works (vgamma)", {
  set.seed(42)
  n_obs <- 200L
  W <- generateW("rectangle", 100, 2, 10)
  model_orders <- list(intercept = "homogeneous", past_obs = 2, past_mean = 1)
  model_orders_dispersion <- list(intercept = "homogeneous", past_obs = 1)
  parameter <- list(intercept = 0.5, past_obs = matrix(c(0.3, 0.2, 0.05), nrow = 3), 
                    past_mean = matrix(c(0.1, 0.05), nrow = 2))
  parameter_dispersion <- list(intercept = 1, past_obs = matrix(c(0.3, 0.2), nrow = 2))
  
  # inverse-link
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vgamma("inverse", dispersion = 0.3))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vgamma("inverse", dispersion = 0.3, copula = "frank", copula_param = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))

  fit <- glmstarma(sim$observations, model_orders, W, family = vgamma("inverse"), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vgamma("inverse"), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")

  # log-link
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vgamma("log", dispersion = matrix(0.9, nrow = 100, ncol = n_obs))))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vgamma("log", dispersion = 0.9, const = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vgamma("log", dispersion = matrix(0.9, nrow = 100, ncol = n_obs), copula = "frank", copula_param = 2)))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vgamma("log", dispersion = 0.9, const = 2, copula = "frank", copula_param = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))

  fit <- glmstarma(sim$observations, model_orders, W, family = vgamma("log"), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vgamma("log"), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")

  sim <- dglmstarma.sim(n_obs, parameter, parameter_dispersion, model_orders, 
              model_orders_dispersion, family = vgamma("log"),
              wlist = W, pseudo_observations = "deviance")
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- dglmstarma.sim(n_obs, parameter, parameter_dispersion, model_orders, 
              model_orders_dispersion, family = vgamma("log", copula = "frank", copula_param = 2),
              wlist = W, pseudo_observations = "deviance")
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))



  # identity-link
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vgamma("identity", dispersion = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vgamma("identity", dispersion = 2, copula = "frank", copula_param = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  fit <- glmstarma(sim$observations, model_orders, W, family = vgamma("identity"), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vgamma("identity"), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")

})


testthat::skip_on_cran()
test_that("sampling and fitting works (vinverse.gaussian)", {
  set.seed(42)
  n_obs <- 200L
  W <- generateW("rectangle", 100, 2, 10)
  model_orders <- list(intercept = "homogeneous", past_obs = 2, past_mean = 1)
  model_orders_dispersion <- list(intercept = "homogeneous", past_obs = 1)
  parameter <- list(intercept = 0.5, past_obs = matrix(c(0.3, 0.2, 0.05), nrow = 3), 
                    past_mean = matrix(c(0.1, 0.05), nrow = 2))
  parameter_dispersion <- list(intercept = 1, past_obs = matrix(c(0.3, 0.2), nrow = 2))
  
  # 1/mu^2-link
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vinverse.gaussian("1/mu^2", dispersion = matrix(2, nrow = 100, ncol = n_obs))))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vinverse.gaussian("1/mu^2", dispersion = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vinverse.gaussian("1/mu^2", dispersion = matrix(2, nrow = 100, ncol = n_obs))))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vinverse.gaussian("1/mu^2", dispersion = 2, copula = "frank", copula_param = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  fit <- glmstarma(sim$observations, model_orders, W, family = vinverse.gaussian("1/mu^2"), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vinverse.gaussian("1/mu^2"), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")

  # inverse-link
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vinverse.gaussian("inverse", dispersion = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vinverse.gaussian("inverse", dispersion = 2, copula = "frank", copula_param = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  fit <- glmstarma(sim$observations, model_orders, W, family = vinverse.gaussian("inverse"), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vinverse.gaussian("inverse"), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")



  # identity-link
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vinverse.gaussian("identity", dispersion = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vinverse.gaussian("identity", dispersion = 2, copula = "frank", copula_param = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  fit <- glmstarma(sim$observations, model_orders, W, family = vinverse.gaussian("identity"), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vinverse.gaussian("identity"), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")

 # log link
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vinverse.gaussian("log", dispersion = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vinverse.gaussian("log", dispersion = 2, copula = "frank", copula_param = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  fit <- glmstarma(sim$observations, model_orders, W, family = vinverse.gaussian("log"), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vinverse.gaussian("log"), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")

  sim <- dglmstarma.sim(n_obs, parameter, parameter_dispersion, model_orders, 
              model_orders_dispersion, family = vinverse.gaussian("log"),
              wlist = W, pseudo_observations = "deviance")
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- dglmstarma.sim(n_obs, parameter, parameter_dispersion, model_orders, 
              model_orders_dispersion, family = vinverse.gaussian("log", copula = "frank", copula_param = 2),
              wlist = W, pseudo_observations = "deviance")
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))

})


testthat::skip_on_cran()
test_that("sampling and fitting works (vnormal)", {
  set.seed(42)
  n_obs <- 200L
  W <- generateW("rectangle", 100, 2, 10)
  model_orders <- list(intercept = "homogeneous", past_obs = 2, past_mean = 1)
  model_orders_dispersion <- list(intercept = "homogeneous", past_obs = 1)
  parameter <- list(intercept = 0.5, past_obs = matrix(c(0.3, 0.2, 0.05), nrow = 3), 
                    past_mean = matrix(c(0.1, 0.05), nrow = 2))
  parameter_dispersion <- list(intercept = 1, past_obs = matrix(c(0.3, 0.2), nrow = 2))
  
  # log-link
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vnormal("log", dispersion = matrix(2, nrow = 100, ncol = n_obs))))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vnormal("log", dispersion = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vnormal("log", dispersion = matrix(2, nrow = 100, ncol = n_obs), copula = "frank", copula_param = 2)))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vnormal("log", dispersion = 2, copula = "frank", copula_param = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  fit <- glmstarma(sim$observations, model_orders, W, family = vnormal("log"), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vnormal("log"), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")

  # identity-link
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vnormal("identity", dispersion = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = vnormal("identity", dispersion = 2, copula = "frank", copula_param = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  fit <- glmstarma(sim$observations, model_orders, W, family = vnormal("identity"), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vnormal("identity"), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")

  sim <- dglmstarma.sim(n_obs, parameter, parameter_dispersion, model_orders, 
              model_orders_dispersion, family = vnormal("identity"),
              wlist = W, pseudo_observations = "deviance")
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- dglmstarma.sim(n_obs, parameter, parameter_dispersion, model_orders, 
              model_orders_dispersion, family = vnormal("identity", copula = "frank", copula_param = 2),
              wlist = W, pseudo_observations = "deviance")
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))


 # inverse link
  parameter_inverse <- list(intercept = 50, past_obs = matrix(c(0.3, 0.2, 0.05), nrow = 3), 
                  past_mean = matrix(c(0.1, 0.05), nrow = 2))

  sim <- glmstarma.sim(n_obs, parameter_inverse, model_orders, W, family = vnormal("inverse", dispersion = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  sim <- glmstarma.sim(n_obs, parameter_inverse, model_orders, W, family = vnormal("inverse", dispersion = 2, copula = "frank", copula_param = 2))
  expect_true(is.list(sim))
  expect_true(all(sim$observations < 10000))
  fit <- glmstarma(sim$observations, model_orders, W, family = vnormal("inverse"), control = list(dispersion_est_type = "deviance", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
  fit <- glmstarma(sim$observations, model_orders, W, family = vnormal("inverse"), control = list(dispersion_est_type = "pearson", maxit = 100L))
  expect_s3_class(fit, "glmstarma")
})



testthat::skip_on_cran()
test_that("time-varying dispersion parameters work in glmstarma", {
  dat <- chickenpox_test_data()
  chickenpox <- dat$chickenpox
  population_hungary <- dat$population_hungary
  W_hungary <- dat$W_hungary
  
  # time-varying dispersion parameters
  set.seed(42)
  fam <- vquasipoisson("log", dispersion = matrix(runif(length(chickenpox), 1, 20), nrow = nrow(chickenpox)))
  result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                  family = fam, control = list(maxit = 100L))
  expect_s3_class(result, "glmstarma")
  expect_error(predict(result, type = "sample"))

  # with copula
  set.seed(42)
  fam <- vquasipoisson("log", dispersion = matrix(runif(length(chickenpox), 1, 20), nrow = nrow(chickenpox)), copula = "frank", copula_param = 2)
  result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                  family = fam, control = list(maxit = 100L))
  expect_s3_class(result, "glmstarma")
  expect_error(predict(result, type = "sample"))

  # only space-varying dispersion parameters
  set.seed(42)
  fam <- vquasipoisson("log", dispersion = runif(nrow(chickenpox), 1, 20))
  result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary,
                       family = fam, control = list(maxit = 100L))
  expect_s3_class(result, "glmstarma")
  expect_error(predict(result, type = "sample"))

  # with copula
  set.seed(42)
  fam <- vquasipoisson("log", dispersion = runif(nrow(chickenpox), 1, 20), copula = "frank", copula_param = 2)
  result <- glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
                  family = fam, control = list(maxit = 100L))
  expect_s3_class(result, "glmstarma")
  expect_error(predict(result, type = "sample"))

 # Prediction via sampling not possible in this case. dglmstarma is needed for that.

})





testthat::skip_on_cran()
test_that("some more code coverage", {
  set.seed(42)
  n_obs <- 200L
  W <- generateW("rectangle", 100, 2, 10)
  model_orders <- list(intercept = "homogeneous", past_obs = 2, past_mean = 1)
  model_orders_dispersion <- list(intercept = "homogeneous", past_obs = 1)
  parameter <- list(intercept = 0.5, past_obs = matrix(c(0.3, 0.2, 0.05), nrow = 3), 
                    past_mean = matrix(c(0.1, 0.05), nrow = 2))
  parameter_dispersion <- list(intercept = 1, past_obs = matrix(c(0.3, 0.2), nrow = 2))
  

  fam <- vpoisson()
  fam$link <- "invalid"
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = fam))
  fam <- vpoisson(copula = "frank", copula_param = 2)
  fam$link <- "invalid"
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = fam))

  fam <- vquasipoisson()
  fam$link <- "invalid"
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = fam))
  fam <- vquasipoisson(copula = "frank", copula_param = 2)
  fam$link <- "invalid"
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = fam))

  fam <- vnegative.binomial()
  fam$link <- "invalid"
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = fam))
  fam <- vnegative.binomial(copula = "frank", copula_param = 2)
  fam$link <- "invalid"
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = fam))

  fam <- vbinomial(size = 10)
  fam$link <- "invalid"
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = fam))
  fam <- vbinomial(size = 10, copula = "frank", copula_param = 2)
  fam$link <- "invalid"
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = fam))

  fam <- vquasibinomial(size = 10)
  fam$link <- "invalid"
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = fam))
  fam <- vquasibinomial(size = 10, copula = "frank", copula_param = 2)
  fam$link <- "invalid"
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = fam))

  fam <- vgamma()
  fam$link <- "invalid"
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = fam))
  fam <- vgamma(copula = "frank", copula_param = 2)
  fam$link <- "invalid"
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = fam))

  fam <- vinverse.gaussian()
  fam$link <- "invalid"
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = fam))
  fam <- vinverse.gaussian(copula = "frank", copula_param = 2)
  fam$link <- "invalid"
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = fam))

  fam <- vnormal()
  fam$link <- "invalid"
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = fam))
  fam <- vnormal(copula = "frank", copula_param = 2)
  fam$link <- "invalid"
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = fam))


  # Use invalid distribution instead of link to increase code coverage
  fam <- vpoisson()
  fam$distribution <- "invalid"
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = fam))
  fam <- vpoisson(copula = "frank", copula_param = 2)
  fam$distribution <- "invalid"
  expect_error(sim <- glmstarma.sim(n_obs, parameter, model_orders, W, family = fam))



})
















