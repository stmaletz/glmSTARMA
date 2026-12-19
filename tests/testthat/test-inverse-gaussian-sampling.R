test_that("inverse Gaussian sampling agrees for fixed and modelled dispersion", {
    withr::local_seed(42)
    means <- c(2, 3)
    dispersions <- c(0.5, 1.5)
    model <- list(intercept = "inhomogeneous")
    wlist <- list(diag(2))
    for (copula in list(NULL, "normal")) {
        copula_param <- if (is.null(copula)) NULL else 0.6
        family <- vinverse.gaussian("identity", dispersion = dispersions,
                                    copula = copula, copula_param = copula_param)
        set.seed(42)
        fixed <- glmstarma.sim(12, list(intercept = means), model,
                               family = family, wlist = wlist, n_start = 1)
        set.seed(42)
        modelled <- dglmstarma.sim(12, list(intercept = means), list(intercept = dispersions),
                                   model, model, family = family, dispersion_link = "identity",
                                   wlist = wlist, n_start = 1)
        expect_identical(fixed$observations, modelled$observations)
        expect_true(all(fixed$observations > 0 & is.finite(fixed$observations)))
    }
})

test_that("inverse Gaussian draws scale with the mean at a fixed mean-dispersion product", {
    withr::local_seed(42)
    simulate <- function(scale, copula) {
        set.seed(42)
        family <- vinverse.gaussian("identity", dispersion = 0.5 / scale, copula = copula,
                                    copula_param = if (is.null(copula)) NULL else 0.6)
        glmstarma.sim(12, list(intercept = 2 * scale), list(intercept = "homogeneous"),
                      family = family, wlist = list(diag(2)), n_start = 1)$observations
    }
    for (copula in list(NULL, "normal")) {
        reference <- simulate(1, copula)
        expect_equal(simulate(1e160, copula) / 1e160, reference, tolerance = 1e-12)
        expect_equal(simulate(1e-160, copula) / 1e-160, reference, tolerance = 1e-12)
    }
})

test_that("inverse Gaussian sampling keeps small roots when the quadratic terms are large", {
    withr::local_seed(42)
    model <- list(intercept = "homogeneous")
    wlist <- list(diag(2))
    for (copula in list(NULL, "normal")) {
        copula_param <- if (is.null(copula)) NULL else 0.6
        family <- vinverse.gaussian("identity", dispersion = 1,
                                    copula = copula, copula_param = copula_param)
        set.seed(42)
        sim <- dglmstarma.sim(12, list(intercept = 1e12), list(intercept = 1),
                              model, model, family = family, dispersion_link = "identity",
                              wlist = wlist, n_start = 1)
        expect_true(all(sim$observations > 0 & is.finite(sim$observations)))

        family <- vinverse.gaussian("identity", dispersion = 1e308,
                                    copula = copula, copula_param = copula_param)
        set.seed(42)
        sim <- glmstarma.sim(12, list(intercept = 1e308), model,
                             family = family, wlist = wlist, n_start = 1)
        expect_true(all(sim$observations > 0 & is.finite(sim$observations)))
    }
})

test_that("inverse Gaussian sampling rejects invalid modelled dispersion", {
    model <- list(intercept = "homogeneous")
    for (intercept in c(0, 1e308)) {
        link <- if (intercept == 0) "identity" else "log"
        expect_error(dglmstarma.sim(2, list(intercept = 2), list(intercept = intercept),
                                    model, model, family = vinverse.gaussian("identity"),
                                    dispersion_link = link, wlist = list(diag(2)), n_start = 1),
                     "Inverse Gaussian sampling requires finite positive dispersion")
    }
})
