test_that("spatial weight plots support matrices and each network layout", {
    withr::local_pdf(NULL)
    rectangle <- generateW("rectangle", dim = 6L, maxOrder = 1L, width = 3L)
    line <- generateW("line", dim = 4L, maxOrder = 1L)
    circle <- generateW("circle", dim = 4L, maxOrder = 1L)

    expect_output(print(rectangle), "Width of grid: 2 x 3")
    expect_output(print(generateW("line", dim = 4L, maxOrder = 0L)), "1 matrix")
    expect_identical(withVisible(plot(rectangle, order = 1L)),
                     list(value = rectangle, visible = FALSE))
    expect_identical(plot(rectangle, order = 1L, col = "red"), rectangle)
    expect_identical(plot(rectangle, order = 1L, type = "network"), rectangle)
    expect_identical(plot(line, order = 1L, type = "network"), line)
    expect_identical(plot(circle, order = 1L, type = "network"), circle)
    expect_error(plot(rectangle, order = 2L), "exceeds the number")
    expect_error(generateW("rectangle", dim = 0L, maxOrder = 1L, width = 1L),
                 "must not exceed 0")
})

test_that("a spatially constant covariate can be plotted as a time series", {
    withr::local_pdf(NULL)
    expect_invisible(plot(SpatialConstant(c(1, 4, 2))))
})

test_that("simulation plots aggregate the selected locations of the requested series", {
    withr::local_pdf(NULL)
    withr::local_seed(217)
    model <- list(intercept = "homogeneous")
    weights <- list(diag(3))
    glm <- glmstarma.sim(6L, list(intercept = 1), model, family = vpoisson(),
                         wlist = weights, n_start = 1L)
    dglm <- dglmstarma.sim(6L, list(intercept = 1), list(intercept = 0.1), model,
                           model, family = vquasipoisson(), wlist = weights, n_start = 1L)

    columns <- list()
    aggregate <- function(x) {
        columns[[length(columns) + 1L]] <<- x
        sum(x)
    }

    expect_invisible(plot(glm, locations = c(3L, 1L), aggregate_fun = aggregate))
    expect_equal(do.call(cbind, columns), get_observations(glm)[c(3L, 1L), ])

    series <- list(observations = get_observations(dglm),
                   pseudo = get_pseudo_observations(dglm),
                   dispersion = get_dispersion_values(dglm))
    for (name in names(series)) {
        columns <- list()
        expect_invisible(plot(dglm, which_plot = name, locations = 2L,
                              aggregate_fun = aggregate))
        expect_equal(do.call(cbind, columns), series[[name]][2L, , drop = FALSE])
    }

    expect_error(plot(glm, locations = 1.5), "locations must be row indices")
    expect_error(plot(dglm, locations = 4L), "locations must not exceed")
})
