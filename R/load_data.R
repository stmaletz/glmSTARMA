# -----------------------------------------------------------------------------
# File: load_data.R
# Purpose: Download, cache and remove example datasets
# Author: Steffen Maletz
# Last modified: 2026-12-17
# -----------------------------------------------------------------------------

#' @title Load Example Datasets
#'
#' @description Download and return datasets from the glmSTARMA GitHub repository 
#'
#' @param name Name of the dataset to load. One of \code{"rota"}, \code{"chickenpox"}, or \code{"sst"}.
#' @param refresh Logical; re-download the dataset if it already exists locally.
#' @param directory Directory where the dataset should be cached. Defaults to a user-specific data directory of the \code{glmSTARMA} package.
#'
#' @return A named list of objects
#' @details
#' This function downloads example datasets from the glmSTARMA GitHub repository and caches them in a directory specified by the user.
#' The default directory is a user-specific data directory of the \code{glmSTARMA} package.
#' If the dataset has already been downloaded to the specified directory, it is loaded from the local cache unless \code{refresh = TRUE} is specified.
#' A failed refresh reports an error and preserves the previously cached file.
#'
#' @seealso \code{\link{delete_glmSTARMA_data}}, \code{\link{rota}}, \code{\link{chickenpox}}, \code{\link{sst}} 
#' @examples
#' \donttest{
#' # Load the 'chickenpox' dataset
#' chickenpox_data <- load_data("chickenpox", directory = tempdir())
#' str(chickenpox_data)
#' }
#' @export
load_data <- function(name = NULL, refresh = FALSE, directory = tools::R_user_dir("glmSTARMA", which = "data")) {
  stopifnot("Only one dataset can be loaded at a time" = length(name) == 1,
            "Parameter 'refresh' must be of type logical" = is.logical(refresh),
            "Parameter 'refresh' must be of length 1" = length(refresh) == 1,
            "name must be in 'rota', 'chickenpox', or 'sst')" = name %in% c("rota", "chickenpox", "sst"))

  # GitHub raw URL
  base_url <- "https://raw.githubusercontent.com/stmaletz/glmSTARMA/main/data-raw"
  file_name <- paste0(name, ".rda")
  url <- paste0(base_url, "/", file_name)

  # user data directory
  if (!dir.exists(directory)) {
    dir.create(directory, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(directory)) {
      stop("Could not create the dataset cache directory: ", directory, call. = FALSE)
    }
  }
  data_file <- file.path(directory, file_name)

  read_dataset <- function(path) {
    env <- new.env(parent = emptyenv())
    objects <- load(path, envir = env)
    mget(objects, envir = env)
  }
  if (file.exists(data_file) && !isTRUE(refresh)) {
    return(read_dataset(data_file))
  }

  # Stage the download beside the cache so it can be published with one rename.
  download_file <- tempfile(pattern = paste0(".", file_name, "-"), tmpdir = directory)
  on.exit(unlink(download_file, expand = FALSE), add = TRUE)
  download_error <- function(reason) {
    stop("Data could not be downloaded.\nURL: ", url, "\n", reason, call. = FALSE)
  }
  status <- tryCatch(
    utils::download.file(url, download_file, mode = "wb", quiet = TRUE),
    error = function(e) download_error(conditionMessage(e))
  )
  if (!isTRUE(status == 0L)) {
    download_error(paste("The download returned status", status))
  }

  dataset <- tryCatch(
    read_dataset(download_file),
    error = function(e) {
      stop("Downloaded dataset '", name, "' is invalid: ", conditionMessage(e), call. = FALSE)
    }
  )
  if (!suppressWarnings(file.rename(download_file, data_file))) {
    stop("Could not replace the cached dataset at ", data_file, ".", call. = FALSE)
  }
  dataset
}



#' @title Delete Cached Example Datasets
#' @description Delete one or more cached example datasets downloaded via \code{load_data()}.
#' @param name Name(s) of the dataset(s) to delete. One or more of \code{"rota"}, \code{"chickenpox"}, or \code{"sst"}. If \code{NULL} (default), no action is taken.
#' @return Invisibly returns \code{TRUE} if all specified datasets were deleted, \code{FALSE} otherwise.
#' @details
#' This function deletes datasets that were previously downloaded and cached using \code{load_data()}
#' from the user-specific data directory.
#' If no datasets are found in the cache, a message is printed and no action is taken.
#' If a file cannot be deleted, a message identifies it and the remaining requested deletions are attempted.
#' @seealso \code{\link{load_data}}, \code{\link{rota}}, \code{\link{chickenpox}}, \code{\link{sst}} 
#' @examples
#' delete_glmSTARMA_data("chickenpox")  # Only gives a message if dataset is not cached
#' @export
delete_glmSTARMA_data <- function(name = NULL) {
    data_dir <- tools::R_user_dir("glmSTARMA", which = "data")

    if(!dir.exists(data_dir)){
        message("There is no dataset to delete.")
        return(invisible(FALSE))
    }
    files <- list.files(data_dir, pattern = "\\.rda$", full.names = TRUE)
    if(length(files) == 0){
        message("There is no dataset to delete.")
        return(invisible(FALSE))
    }

    if(!is.null(name)){
        stopifnot("You can only delete the datasets downloaded with functions of the glmSTARMA package" = all(name %in% c("rota", "chickenpox", "sst")))
        rtrn_val <- TRUE
        for(nam in name){
            target <- file.path(data_dir, paste0(nam, ".rda"))

            if(!file.exists(target)){
                message("The dataset '", nam, "' is not in the cache.", call. = FALSE)
                rtrn_val <- FALSE
            } else if (unlink(target, expand = FALSE) != 0L) {
                message("Could not delete the cached dataset '", nam, "': ", target)
                rtrn_val <- FALSE
            } else {
                message("Deleted: ", nam)
            }
        }
        return(invisible(rtrn_val))
    }
}
