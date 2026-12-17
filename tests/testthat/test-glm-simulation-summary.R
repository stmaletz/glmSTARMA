test_that("printing a GLM simulation summary shows its stored statistics", {
    withr::local_seed(42)
    sim <- glmstarma.sim(5L, list(intercept = 1), list(intercept = "homogeneous"),
                         family = vpoisson(), wlist = list(diag(2)), n_start = 1L)
    result <- summary(sim)
    digits <- 5L
    output <- capture.output(printed <- withVisible(print(result, digits = digits)))

    expect_true(sprintf("Overall mean: %.*f | Var: %.*f",
                        digits, result$mean, digits, result$var) %in% output)
    quantiles <- capture.output(print(format(result$quantiles, digits = digits)))
    expect_identical(tail(output, length(quantiles)), quantiles)
    expect_identical(printed, list(value = result, visible = FALSE))
})
