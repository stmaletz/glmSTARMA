test_that("softplus response predictions are stable across the count families", {
    ts <- matrix(c(2, 4, 3, 5, 3, 4, 5, 6), 2)
    template <- glmstarma(ts, list(intercept = "inhomogeneous"), list(diag(2)), vpoisson())
    forecast <- function(family, links) {
        model <- template
        model$family <- family
        model$coefficients_list$intercept[] <- links
        drop(predict(model))
    }
    families <- list(
        function(scale) vpoisson("softplus", const = scale),
        function(scale) vquasipoisson("softplus", const = scale, dispersion = 1),
        function(scale) vnegative.binomial("softplus", const = scale, dispersion = 0.2)
    )
    for (family in families) {
        links <- c(-1.2, 2.7)
        expect_equal(forecast(family(0.7), links), 0.7 * log1p(exp(links / 0.7)))
        expect_equal(forecast(family(1), c(-1000, 1000)), c(0, 1000))
        expect_equal(forecast(family(1e-300), c(-1, 1)), c(0, 1))
        scale <- 1e305
        mean <- forecast(family(scale), c(-1e308, 0))[1]
        expect_equal(log(mean), log(scale) - 1e308 / scale)
    }
})

test_that("softclipping response predictions avoid overflow and cancellation", {
    ts <- matrix(c(2, 4, 3, 5, 3, 4, 5, 6), 2)
    template <- glmstarma(ts, list(intercept = "inhomogeneous"), list(diag(2)), vpoisson())
    size <- c(5, 9)
    families <- list(
        function(scale) vbinomial("softclipping", size = size, const = scale),
        function(scale) vquasibinomial("softclipping", size = size, const = scale, dispersion = 1)
    )
    for (family in families) {
        forecast <- function(scale, links) {
            model <- template
            model$family <- family(scale)
            model$coefficients_list$intercept[] <- links
            drop(predict(model)) / size
        }
        links <- c(-0.2, 1.3)
        expect_equal(forecast(0.4, links), 0.4 * log((1 + exp(links / 0.4)) /
                                                       (1 + exp((links - 1) / 0.4))))
        expect_equal(forecast(1, c(-1000, 1000)), c(0, 1))
        expect_equal(forecast(1e-300, c(0.25, 0.75)), c(0.25, 0.75))
        expect_equal(forecast(1e308, c(0.25, 0.75)), c(0.5, 0.5))
        expect_equal(log(forecast(1e306, c(-1e308, 0))[1]), -100)
    }
})

test_that("soft links reconstruct fitted values for forecast feedback", {
    ts <- matrix(c(2, 4, 3, 5, 3, 4, 5, 6), 2)
    template <- glmstarma(ts, list(past_obs = 0, past_mean = 0), list(diag(2)), vpoisson())
    forecast <- function(family, means) {
        model <- template
        model$family <- family
        model$fitted.values[,] <- means
        model$coefficients_list$intercept[] <- 0
        model$coefficients_list$past_obs[] <- 0
        model$coefficients_list$past_mean[] <- 1
        drop(predict(model, type = "link"))
    }
    means <- c(1000, 1e-20)
    expect_equal(forecast(vpoisson("softplus"), means) / means, c(1, 1))
    expect_equal(forecast(vbinomial("softclipping", size = c(5, 9), const = 1e-300),
                          c(1, 7.2)), c(0.2, 0.8))
})

test_that("soft links give finite fitting derivatives for extreme scales", {
    wlist <- list(diag(2))
    ts <- matrix(c(995, 1005, 1000, 1010, 990, 1000), 2)
    fit <- glmstarma(ts, wlist = wlist, family = vpoisson("softplus"),
                      control = list(parameter_init = list(intercept = 1000), maxit = 1L))
    expect_equal(drop(fit$information), length(ts) / 1000)

    ts <- matrix(c(1, 2, 3, 2, 4, 3), 2)
    fit <- glmstarma(ts, wlist = wlist, family = vbinomial("softclipping", size = 10, const = 1e-300),
                      control = list(parameter_init = list(intercept = 0.25), maxit = 1L))
    expect_equal(drop(fit$information), length(ts) * 10 / (0.25 * 0.75))
})
