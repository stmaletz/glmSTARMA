test_that("load_data publishes a complete download and reuses the cache", {
    directory <- file.path(withr::local_tempdir(), "cache")
    cache_file <- file.path(directory, "rota.rda")
    downloads <- 0L
    testthat::local_mocked_bindings(
        download.file = function(url, destfile, ...) {
            downloads <<- downloads + 1L
            expect_identical(
                normalizePath(dirname(destfile), winslash = "/", mustWork = TRUE),
                normalizePath(directory, winslash = "/", mustWork = TRUE)
            )
            expect_false(identical(basename(destfile), basename(cache_file)))
            if (downloads == 2L) {
                expect_identical(load_data("rota", directory = directory)$dataset, 1L)
            }
            dataset <- downloads
            save(dataset, file = destfile)
            0L
        },
        .package = "utils"
    )

    expect_identical(load_data("rota", directory = directory), list(dataset = 1L))
    expect_identical(load_data("rota", refresh = TRUE, directory = directory), list(dataset = 2L))
    expect_identical(load_data("rota", directory = directory), list(dataset = 2L))
    expect_identical(downloads, 2L)
    expect_identical(list.files(directory, all.files = TRUE, no.. = TRUE), "rota.rda")
})

test_that("a download exception leaves the previous cache byte-for-byte intact", {
    directory <- withr::local_tempdir()
    cache_file <- file.path(directory, "rota.rda")
    dataset <- 1:3
    save(dataset, file = cache_file)
    original <- readBin(cache_file, "raw", n = file.size(cache_file))
    testthat::local_mocked_bindings(
        download.file = function(url, destfile, ...) {
            writeLines("partial download", destfile)
            stop("connection interrupted")
        },
        .package = "utils"
    )

    expect_error(suppressWarnings(load_data("rota", refresh = TRUE, directory = directory)),
                 "connection interrupted", fixed = TRUE)
    expect_identical(readBin(cache_file, "raw", n = file.size(cache_file)), original)
    expect_identical(load_data("rota", directory = directory), list(dataset = dataset))
    expect_identical(list.files(directory, all.files = TRUE, no.. = TRUE), "rota.rda")
})

test_that("a nonzero download status prevents publishing a file", {
    directory <- withr::local_tempdir()
    testthat::local_mocked_bindings(
        download.file = function(url, destfile, ...) {
            dataset <- 1:3
            save(dataset, file = destfile)
            1L
        },
        .package = "utils"
    )

    expect_error(load_data("rota", directory = directory), "download.*status 1")
    expect_length(list.files(directory, all.files = TRUE, no.. = TRUE), 0L)
})

test_that("unreadable downloads leave no cache entry and cannot replace a valid one", {
    directory <- withr::local_tempdir()
    cache_file <- file.path(directory, "rota.rda")
    testthat::local_mocked_bindings(
        download.file = function(url, destfile, ...) {
            writeLines("invalid file", destfile)
            0L
        },
        .package = "utils"
    )

    expect_error(suppressWarnings(load_data("rota", directory = directory)), "Downloaded.*invalid")
    expect_length(list.files(directory, all.files = TRUE, no.. = TRUE), 0L)

    dataset <- 4:6
    save(dataset, file = cache_file)
    original <- readBin(cache_file, "raw", n = file.size(cache_file))
    expect_error(suppressWarnings(load_data("rota", refresh = TRUE, directory = directory)),
                 "Downloaded.*invalid")
    expect_identical(readBin(cache_file, "raw", n = file.size(cache_file)), original)
    expect_identical(list.files(directory, all.files = TRUE, no.. = TRUE), "rota.rda")
})

test_that("a failed cache replacement preserves the target and removes the download", {
    directory <- withr::local_tempdir()
    target <- file.path(directory, "rota.rda")
    dir.create(target)
    writeLines("existing data", file.path(target, "sentinel"))
    testthat::local_mocked_bindings(
        download.file = function(url, destfile, ...) {
            dataset <- 1:3
            save(dataset, file = destfile)
            0L
        },
        .package = "utils"
    )

    expect_error(suppressWarnings(load_data("rota", refresh = TRUE, directory = directory)),
                 "Could not replace.*rota")
    expect_identical(readLines(file.path(target, "sentinel")), "existing data")
    expect_identical(list.files(directory, all.files = TRUE, no.. = TRUE), "rota.rda")
})

test_that("a failed cache deletion is reported and later files are still deleted", {
    directory <- withr::local_tempdir()
    blocked <- file.path(directory, "rota.rda")
    removable <- file.path(directory, "chickenpox.rda")
    dir.create(blocked)
    writeLines("keep this file", file.path(blocked, "sentinel"))
    dataset <- 1:3
    save(dataset, file = removable)
    testthat::local_mocked_bindings(R_user_dir = function(...) directory, .package = "tools")

    messages <- character()
    result <- withCallingHandlers(
        withVisible(delete_glmSTARMA_data(c("rota", "chickenpox"))),
        message = function(condition) {
            messages <<- c(messages, trimws(conditionMessage(condition)))
            invokeRestart("muffleMessage")
        }
    )

    expect_identical(result, list(value = FALSE, visible = FALSE))
    expect_identical(messages, c(paste0("Could not delete the cached dataset 'rota': ", blocked),
                                 "Deleted: chickenpox"))
    expect_true(file.exists(file.path(blocked, "sentinel")))
    expect_false(file.exists(removable))
})
