test_that("one-trial quasi-binomial draws are Bernoulli with and without a copula", {
    withr::local_seed(42)
    probabilities <- c(0.3, 0.7)
    model <- list(intercept = "inhomogeneous")
    wlist <- list(diag(2))
    simulate <- function(copula = NULL, copula_param = NULL) {
        set.seed(42)
        glmstarma.sim(7, list(intercept = probabilities), model,
                      family = vquasibinomial("identity", size = 1, dispersion = 1,
                                              copula = copula, copula_param = copula_param),
                      wlist = wlist, n_start = 1, control = list(return_burn_in = TRUE))
    }

    independent <- simulate()
    set.seed(42)
    expect_equal(independent$observations, 1 * (matrix(runif(16), 2) < probabilities))

    dependent <- simulate("normal", 0.7)
    set.seed(42)
    gaussian <- copula::normalCopula(0.7, dim = 2)
    uniforms <- vapply(seq_len(8), function(i) drop(copula::rCopula(1, gaussian)), numeric(2))
    expect_equal(dependent$observations, 1 * (uniforms < probabilities))
})

test_that("quasi-binomial sampling rejects incompatible dispersion before drawing", {
    model <- list(intercept = "homogeneous")
    wlist <- list(diag(2))
    simulate <- function(family) {
        glmstarma.sim(2, list(intercept = 0.4), model, family = family,
                      wlist = wlist, n_start = 1)
    }
    for (copula in list(NULL, "normal")) {
        copula_param <- if (is.null(copula)) NULL else 0.7
        make_family <- function(size, dispersion) {
            suppressWarnings(vquasibinomial("identity", size = size, dispersion = dispersion,
                                            copula = copula, copula_param = copula_param))
        }
        expect_error(simulate(make_family(1, 0.5)), "size 1.*dispersion.*1")
        expect_error(simulate(make_family(1, 1.5)), "size 1.*dispersion.*1")
        expect_error(simulate(make_family(c(1, 4), c(1, 5))), "dispersion.*number of trials")
        observations <- simulate(make_family(c(1, 4), c(1, 4)))$observations
        expect_true(all(observations[1, ] %in% 0:1))
        expect_true(all(observations[2, ] %in% c(0, 4)))
        expect_true(all(simulate(make_family(4, 0.5))$observations %in% 0:4))
    }

    expect_error(dglmstarma.sim(2, list(intercept = 0.4), list(intercept = log(0.5)),
                                model, model, family = vquasibinomial("identity", size = 1),
                                wlist = wlist, n_start = 1), "size 1.*dispersion.*1")
})

test_that("quasi-binomial sampling checks trial buffer dimensions before allocation", {
    for (copula in list(NULL, "normal")) {
        family <- vquasibinomial("identity", size = .Machine$integer.max, dispersion = 1,
                                 copula = copula,
                                 copula_param = if (is.null(copula)) NULL else 0.7)
        expect_error(glmstarma.sim(2, list(intercept = 0.4), list(intercept = "homogeneous"),
                                   family = family, wlist = list(diag(2)), n_start = 1),
                     "Quasi-binomial.*buffer.*maximum R matrix dimension")
    }
})
