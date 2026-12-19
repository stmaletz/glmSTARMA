test_that("quasi-Poisson branching rejects specified underdispersion and copulas", {
    for (dispersion in list(0.5, c(1, 0.5), matrix(c(2, 0.5)))) {
        expect_error(vquasipoisson(dispersion = dispersion, sampling_method = "branching"),
                     "branching.*dispersion.*at least 1")
    }
    expect_error(vquasipoisson(dispersion = 2, sampling_method = "branching",
                              copula = "frank", copula_param = 2), "branching.*copula")
    expect_warning(vquasipoisson(dispersion = 0.5, sampling_method = "negbin"),
                   "Poisson distribution")
})

test_that("quasi-Poisson branching generates Poisson generations up to extinction", {
    withr::local_seed(42)
    means <- c(3, 7)
    dispersions <- c(1, 3)
    sim <- glmstarma.sim(8, list(intercept = means), list(intercept = "inhomogeneous"),
                         family = vquasipoisson("identity", dispersion = dispersions,
                                                sampling_method = "branching"),
                         wlist = list(diag(2)), n_start = 1,
                         control = list(return_burn_in = TRUE))

    set.seed(42)
    expected <- initial_generation <- matrix(0, 2, 9)
    for (time in seq_len(ncol(expected))) {
        runif(2)
        for (site in seq_len(nrow(expected))) {
            root_dispersion <- sqrt(dispersions[site])
            current <- rpois(1, means[site] / root_dispersion)
            expected[site, time] <- initial_generation[site, time] <- current
            while (current > 0) {
                current <- rpois(1, (1 - 1 / root_dispersion) * current)
                expected[site, time] <- expected[site, time] + current
            }
        }
    }
    expect_equal(sim$observations, expected)
    expect_identical(expected[1, ], initial_generation[1, ])
    expect_true(any(expected[2, ] > initial_generation[2, ]))
})

test_that("quasi-Poisson branching rejects underdispersion computed at sampling time", {
    model <- list(intercept = "homogeneous")
    wlist <- list(diag(2))
    family <- vquasipoisson(sampling_method = "branching")
    message <- "branching.*dispersion.*at least 1"

    expect_error(dglmstarma.sim(3, list(intercept = 1), list(intercept = log(0.5)),
                                model, model, family = family,
                                dispersion_link = "log", wlist = wlist, n_start = 1),
                 message)

    ts <- rbind(c(9, 10, 10, 11), c(10, 11, 9, 10))
    fit <- glmstarma(ts, family = family, wlist = wlist)
    expect_lt(fit$dispersion, 1)
    expect_error(predict(fit, type = "sample"), message)
})

test_that("native branching rejects a legacy copula and counts outside the integer range", {
    withr::local_seed(42)
    family <- vquasipoisson("identity", dispersion = 1, sampling_method = "branching")
    simulate <- function(mean, family) {
        glmstarma.sim(2, list(intercept = mean), list(intercept = "homogeneous"),
                      family = family, wlist = list(diag(2)), n_start = 1)
    }
    expect_error(simulate(1e12, family), "branching.*integer range")

    family$copula <- "frank"
    family$copula_param <- 2
    expect_error(simulate(3, family), "branching.*copula")
})
