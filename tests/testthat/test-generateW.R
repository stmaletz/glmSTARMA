test_that("rectangle weights preserve rows with no neighbors at the requested order", {
  weights <- generateW("rectangle", dim = 9, width = 3, maxOrder = 5)
  expect_length(weights, 6)
  expect_true(all(vapply(weights, function(weight) all(is.finite(weight)), logical(1))))
  expect_equal(unname(weights[[4]][5, ]), numeric(9))
  expect_equal(unname(weights[[4]][1, c(3, 7)]), c(0.5, 0.5))
  expect_equal(unname(rowSums(weights[[4]])), c(1, 1, 1, 1, 0, 1, 1, 1, 1))
})

test_that("rectangle weights reject orders beyond the available distances", {
  expect_error(generateW("rectangle", dim = 9, width = 3, maxOrder = 6),
               "maxOrder.*5")
  expect_error(generateW("rectangle", dim = 1, width = 1, maxOrder = 1),
               "maxOrder.*0")
})

test_that("line weights extend to the distance between the endpoints", {
  weights <- generateW("line", dim = 5, maxOrder = 4)
  expected <- matrix(0, 5, 5)
  expected[1, 5] <- expected[5, 1] <- 1

  expect_length(weights, 5)
  expect_equal(unname(weights[[1]]), diag(5))
  expect_true(all(vapply(weights, function(weight) all(is.finite(weight)), logical(1))))
  expect_equal(unname(weights[[5]]), expected)
  expect_equal(unname(rowSums(weights[[4]])), c(1, 1, 0, 1, 1))
})

test_that("line weights reject orders beyond the endpoint distance", {
  expect_error(generateW("line", dim = 5, maxOrder = 5), "maxOrder.*4")
  expect_error(generateW("line", dim = 1, maxOrder = 1), "maxOrder.*0")
})

test_that("empty spatial weight summaries can be printed", {
  expect_warning(weights <- generateW("line", dim = 4, maxOrder = -1),
                 "Returning empty list", fixed = TRUE)
  result <- summary(weights)
  expect_identical(result$densities, numeric(0))

  previous <- result
  previous$densities <- list()
  for (value in list(result, previous)) {
    output <- capture.output(printed <- withVisible(print(value)))
    expect_true("- Number of matrices: 0" %in% trimws(output))
    expect_false(any(grepl("Non-zero proportions", output, fixed = TRUE)))
    expect_identical(printed, list(value = value, visible = FALSE))
  }
})

test_that("non-empty spatial weight summaries show the non-zero proportions", {
  result <- summary(generateW("line", dim = 4, maxOrder = 1))
  expect_identical(result$densities, c(4, 6) / 16)
  expect_output(print(result), "Non-zero proportions", fixed = TRUE)
})

# dimension of matrices is correct
testthat::skip_on_cran()
test_that("dimension of W matrices is correct", {
  methods <- c("rectangle", "line", "circle", "full", "independent")
  dim <- 30
  maxOrder <- 3
  width <- 5
  for(method in methods){
    Wlist <- generateW(method = method, dim = dim, maxOrder = maxOrder, width = width)
    for(W in Wlist){
      expect_equal(dim(W), c(dim, dim))
    }
  }
})


# length of all list is correct
testthat::skip_on_cran()
test_that("length of Wlist is correct", {
  methods <- c("rectangle", "line", "circle")
  dim <- 50
  maxOrder <- 4
  width <- 5
  for(method in methods){
    Wlist <- generateW(method = method, dim = dim, maxOrder = maxOrder, width = width)
    expect_equal(length(Wlist), maxOrder + 1)
  }
  expect_equal(length(generateW(method = "full", dim = dim)), dim^2)
  expect_equal(length(generateW(method = "independent", dim = dim)), dim)
})



# test functions: rectangle, line, circle -> row sums = 1
testthat::skip_on_cran()
test_that("matrices are row-normalized", {
  methods <- c("rectangle", "line", "circle")
  dim <- 100
  maxOrder <- 5
  width <- 10
  for(method in methods){
    Wlist <- generateW(method = method, dim = dim, maxOrder = maxOrder, width = width)
    for(W in Wlist){
      row_sums <- rowSums(W)
      expect_true(all(abs(row_sums - 1) < 1e-10))
    }
  }
})

# test entries of W matrices
testthat::skip_on_cran()
test_that("entries of W matrices are correct", {
  # independent
  dim <- 10
  Wlist_indep <- generateW(method = "independent", dim = dim)
  for(i in 1:dim){
    W <- Wlist_indep[[i]]
    expect_equal(W[i, i], 1)
    expect_equal(sum(W > 0) , 1)
  }
  # full
  Wlist_full <- generateW(method = "full", dim = dim)
  for(i in 1:(dim^2)){
    W <- Wlist_full[[i]]
    expect_equal(sum(W), 1)
    expect_equal(sum(W != 0), 1)
  }
})

testthat::skip_on_cran()
test_that("maxOrder is valid",{
  dim <- 20
  expect_warning(generateW(method = "rectangle", dim = dim, maxOrder = -2, width = 4))
  expect_warning(generateW(method = "line", dim = dim, maxOrder = -5))
  expect_warning(generateW(method = "circle", dim = dim, maxOrder = -2))
  expect_length(generateW(method = "rectangle", dim = dim, maxOrder = 13, width = 4), 14)
  expect_error(generateW(method = "rectangle", dim = dim, maxOrder = 15, width = 4),
               "maxOrder.*13")
  expect_length(generateW(method = "line", dim = dim, maxOrder = 11), 12)
  expect_error(generateW(method = "line", dim = dim, maxOrder = 20), "maxOrder.*19")
  expect_warning(generateW(method = "circle", dim = dim, maxOrder = 11))

  expect_equal(length(generateW(method = "line", dim = dim, maxOrder = 0)), 1)
  expect_equal(length(generateW(method = "circle", dim = dim, maxOrder = 0)), 1)
  expect_equal(length(generateW(method = "rectangle", dim = dim, maxOrder = 0, width = 4)), 1)

})

testthat::skip_on_cran()
test_that("width is valid for rectangle method",{
  dim <- 30
  maxOrder <- 4
  expect_error(generateW(method = "rectangle", dim = dim, maxOrder = maxOrder, width = 0))
  expect_error(generateW(method = "rectangle", dim = dim, maxOrder = maxOrder, width = -3))
  expect_error(generateW(method = "rectangle", dim = dim, maxOrder = maxOrder, width = 7))
})

testthat::skip_on_cran()
test_that("method argument is valid",{
  dim <- 25
  maxOrder <- 3
  width <- 5
  expect_error(generateW(method = "invalid_method", dim = dim, maxOrder = maxOrder, width = width))
})
