test_that("simulation and its summary work without stats attached", {
    package_path <- getNamespaceInfo(asNamespace("glmSTARMA"), "path")
    load_package <- if (file.exists(file.path(package_path, "Meta", "package.rds"))) {
        paste0("loadNamespace('glmSTARMA', lib.loc = ", deparse1(dirname(package_path)), ")")
    } else {
        paste0("pkgload::load_all(", deparse1(package_path), ", compile = FALSE, quiet = TRUE)")
    }
    script <- withr::local_tempfile(fileext = ".R")
    writeLines(c(
        paste0(".libPaths(", deparse1(.libPaths()), ")"),
        load_package,
        "stopifnot(!'package:stats' %in% search())",
        "set.seed(42)",
        "families <- list(glmSTARMA::vpoisson(),",
        "                 glmSTARMA::vpoisson(copula = 'normal', copula_param = 0.5))",
        "for (family in families) {",
        "    sim <- glmSTARMA::glmstarma.sim(5L, list(intercept = 1),",
        "                                    list(intercept = 'homogeneous'), family = family,",
        "                                    wlist = list(diag(2)), n_start = 1L)",
        "    stopifnot(identical(dim(sim$observations), c(2L, 5L)),",
        "              all(is.finite(sim$observations)),",
        "              identical(summary(sim)$var, stats::var(as.vector(sim$observations))))",
        "}",
        "stopifnot(!'package:stats' %in% search())"
    ), script)
    withr::local_envvar(c(R_DEFAULT_PACKAGES = "NULL"))
    output <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
                                       c("--vanilla", shQuote(script)), stdout = TRUE, stderr = TRUE))
    status <- attr(output, "status")
    expect_true(is.null(status), info = paste(output, collapse = "\n"))
})
