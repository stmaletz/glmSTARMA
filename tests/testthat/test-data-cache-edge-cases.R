test_that("load_data reports a cache path that cannot be created", {
    parent <- tempfile(tmpdir = withr::local_tempdir())
    writeLines("existing file", parent)
    cache <- file.path(parent, "cache")

    expect_error(suppressWarnings(load_data("chickenpox", directory = cache)),
                 "Could not create the dataset cache directory")
    expect_identical(readLines(parent), "existing file")
})

test_that("deleting a missing or empty cache reports that there are no datasets", {
    withr::local_envvar(R_USER_DATA_DIR = withr::local_tempdir())
    expect_message(missing <- withVisible(delete_glmSTARMA_data("chickenpox")),
                   "There is no dataset to delete.", fixed = TRUE)
    expect_identical(missing, list(value = FALSE, visible = FALSE))

    dir.create(tools::R_user_dir("glmSTARMA", "data"), recursive = TRUE)
    expect_message(result <- withVisible(delete_glmSTARMA_data("chickenpox")),
                   "There is no dataset to delete.", fixed = TRUE)
    expect_identical(result, list(value = FALSE, visible = FALSE))
})
