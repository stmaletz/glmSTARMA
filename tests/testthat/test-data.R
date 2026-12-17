test_that("load_data retrieves the requested dataset into the caller's cache", {
    directory <- file.path(withr::local_tempdir(), "cache")
    datasets <- list(
        sst = list(SST = 1:3, W_directed = diag(2), locations = c("A", "B")),
        rota = list(rota = 2:4, gdr_feature = c(TRUE, FALSE),
                    population_germany = c(2, 3), W_germany = list(diag(2))),
        chickenpox = list(chickenpox = 3:5, population_hungary = c(4, 5),
                          W_hungary = list(diag(2)))
    )
    local_mocked_bindings(
        download.file = function(url, destfile, ...) {
            dataset <- tools::file_path_sans_ext(basename(url))
            objects <- datasets[[dataset]]
            save(list = names(objects), envir = list2env(objects, parent = emptyenv()),
                 file = destfile)
            0L
        },
        .package = "utils"
    )
    for (name in names(datasets)) {
        expect_identical(load_data(name, directory = directory), datasets[[name]])
    }
    expect_setequal(list.files(directory), paste0(names(datasets), ".rda"))
    expect_error(load_data("invalid_dataset"), "name must be in 'rota', 'chickenpox', or 'sst'")
})

test_that("data can be deleted", {
    directory <- withr::local_tempdir()
    local_mocked_bindings(R_user_dir = function(...) directory, .package = "tools")
    expect_message(x <- delete_glmSTARMA_data("sst"), "There is no dataset to delete.")
    expect_false(x)

    chickenpox <- 3:5
    cache_file <- file.path(directory, "chickenpox.rda")
    save(chickenpox, file = cache_file)
    expect_message(x <- delete_glmSTARMA_data("rota"), "is not in the cache.")
    expect_false(x)
    expect_message(x <- delete_glmSTARMA_data("chickenpox"), "Deleted: chickenpox")
    expect_true(x)
    expect_false(file.exists(cache_file))
})


test_that("existing file is loaded without download", {
  tmp_dir <- withr::local_tempdir()

  x <- data.frame(a = 1:3)
  save(x, file = file.path(tmp_dir, "rota.rda"))

  res <- load_data("rota", directory = tmp_dir)

  expect_equal(res$x, x)
})


test_that("refresh downloads new file", {

  tmp_dir <- withr::local_tempdir()

  with_mocked_bindings(
    {
      res <- load_data(
        "rota",
        directory = tmp_dir,
        refresh = TRUE
      )

      expect_equal(res$x, data.frame(a = 1:3))
    },
    "download.file" = function(url, destfile, ...) {
      x <- data.frame(a = 1:3)
      save(x, file = destfile)
      0
    },
    .package = "utils"
  )
})


test_that("load_data throws error when download fails and no cache exists", {
  tmp_dir <- withr::local_tempdir()

  local_mocked_bindings(
    download.file = function(url, destfile, ...) stop("Simulated network error"),
    .package = "utils"
  )

  expect_error(
    load_data("rota", directory = tmp_dir),
    "Data could not be downloaded"
  )
})


test_that("delete_glmSTARMA_data messages when directory has no .rda files", {
  tmp_dir <- withr::local_tempdir()

  local_mocked_bindings(
    R_user_dir = function(...) tmp_dir,
    .package = "tools"
  )

  expect_message(
    result <- delete_glmSTARMA_data("rota"),
    "There is no dataset to delete"
  )
  expect_false(result)
})

