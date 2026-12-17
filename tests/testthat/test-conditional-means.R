test_that("sampling rejects means outside the family support", {
    withr::local_seed(42)
    model <- list(intercept = "homogeneous")
    wlist <- list(diag(2))
    simulate <- function(intercept, family) {
        glmstarma.sim(3, list(intercept = intercept), model, family = family,
                      wlist = wlist, n_start = 1)
    }
    expect_error(simulate(2, vbinomial("identity")), "conditional mean.*sampling.*binomial")
    expect_error(simulate(0, vgamma("identity")), "conditional mean.*sampling.*gamma")
    expect_error(simulate(1000, vnormal("log")), "conditional mean.*sampling.*gaussian")
    expect_error(dglmstarma.sim(3, list(intercept = 2), list(intercept = 0),
                                model, model, family = vquasibinomial("identity"),
                                wlist = wlist, n_start = 1), "conditional mean.*sampling.*binomial")

    fitted_model <- glmstarma(matrix(c(0, 1, 0, 1, 1, 1, 0, 1), 2),
                               wlist = wlist, family = vbinomial("identity"))
    fitted_model$coefficients_list$intercept[] <- 2
    expect_error(predict(fitted_model, type = "sample"), "conditional mean.*sampling.*binomial")
})

test_that("sampling accepts valid zero and binomial boundary means", {
    withr::local_seed(42)
    wlist <- list(diag(2))
    model <- list(intercept = "inhomogeneous")
    simulate <- function(intercepts, family) {
        glmstarma.sim(3, list(intercept = intercepts), model, family = family,
                      wlist = wlist, n_start = 1)$observations
    }
    expect_equal(simulate(c(0, 1), vbinomial("identity", size = c(2, 3))),
                 matrix(c(0, 3), nrow = 2, ncol = 3))
    expect_equal(simulate(c(0, 1), vquasibinomial("identity", size = c(1, 3), dispersion = 1)),
                 matrix(c(0, 3), nrow = 2, ncol = 3))
    expect_equal(simulate(c(0, 0), vpoisson("identity")), matrix(0, 2, 3))
    expect_equal(simulate(c(0, 0), vquasipoisson("identity", dispersion = 2,
                                                sampling_method = "negbin")), matrix(0, 2, 3))
})

test_that("fit validates starting means and rejects out-of-support optimizer steps", {
    ts <- matrix(rep(c(8, 10), 8), nrow = 2)
    wlist <- list(diag(2))
    family <- vbinomial("identity", size = 10)
    for (method in c("nloptr", "optim")) {
        fit <- function(initial, ...) {
            glmstarma(ts, wlist = wlist, family = family,
                      control = list(method = method, parameter_init = initial, ...))
        }
        expect_error(fit(list(intercept = 2)), "Starting parameters.*conditional mean.*binomial")
        expect_error(fit(list(intercept = 1)), "Starting parameters.*conditional mean.*binomial")

        fitted_model <- fit(list(intercept = 0.1))
        expect_equal(unname(coef(fitted_model)), 0.9, tolerance = 1e-5)
        expect_true(is.finite(logLik(fitted_model)))
    }
    expect_error(dglmstarma(ts, wlist = wlist,
                           family = vquasibinomial("identity", size = 10),
                           control = list(parameter_init = list(intercept = 2))),
                 "Starting parameters.*conditional mean.*binomial")
})

test_that("an invalid automatic starting mean is replaced by an interior start", {
    ts <- matrix(rep(c(4, 6, 5, 7, 6, 8, 5, 7), 2), nrow = 2)
    trend <- SpatialConstant(rep(c(20, 30, 40, 50), 2))
    fitted_model <- glmstarma(ts, wlist = list(diag(2)), covariates = list(trend = trend),
                              family = vbinomial("identity", size = 10))
    expect_true(all(fitted(fitted_model) > 0 & fitted(fitted_model) < 10))
    expect_true(is.finite(logLik(fitted_model)))
})
