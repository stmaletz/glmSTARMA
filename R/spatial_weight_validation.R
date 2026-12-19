# -----------------------------------------------------------------------------
# File: spatial_weight_validation.R
# Purpose: Validate spatial weight matrices and model order coverage
# Author: Steffen Maletz
# Last modified: 2026-12-17
# -----------------------------------------------------------------------------

#' Validate spatial weight matrices and establish the location count
#'
#' @details
#' **Callers**
#'
#' - glmstarma(), dglmstarma(), glmstarma.sim() and dglmstarma.sim() before validating data dimensions.
#'
#' **Contract**
#'
#' - Accepts dense numeric matrices and dgCMatrix objects. All share the same square dimensions.
#' - Non-normalized rows trigger a warning. check_length_of_wlist() checks coverage of the required spatial orders.
#' @param wlist Required list of spatial weight matrices.
#' @param ... Named optional weight lists for individual terms.
#' @return The common location count, invisibly.
#' @noRd
wlist_check <- function(wlist, ...) {
  weight_lists <- list(wlist = wlist, ...)
  expected_dim <- NULL
  tolerance <- sqrt(.Machine$double.eps)

  for (argument in names(weight_lists)) {
    weights <- weight_lists[[argument]]
    if (is.null(weights) && argument != "wlist") {
      next
    }
    if (!is.list(weights) || !length(weights)) {
      stop(sprintf("'%s' must be a non-empty list of spatial weight matrices.", argument),
           call. = FALSE)
    }

    normalized <- TRUE
    for (i in seq_along(weights)) {
      weight <- weights[[i]]
      label <- sprintf("'%s' matrix %d", argument, i)
      sparse <- isS4(weight) && inherits(weight, "dgCMatrix")
      if (sparse && !requireNamespace("Matrix", quietly = TRUE)) {
        stop(sprintf("%s requires the 'Matrix' package.", label), call. = FALSE)
      }
      if (!sparse && (!is.matrix(weight) || !is.numeric(weight))) {
        stop(sprintf("%s must be a real numeric matrix or a 'dgCMatrix'.", label),
             call. = FALSE)
      }
      rows <- nrow(weight)
      if (rows == 0L || rows != ncol(weight)) {
        stop(sprintf("%s must be a non-empty square matrix.", label), call. = FALSE)
      }
      if (is.null(expected_dim)) expected_dim <- rows
      if (rows != expected_dim) {
        stop(sprintf("%s must have %d rows and %d columns.", label, expected_dim, expected_dim),
             call. = FALSE)
      }

      values <- if (sparse) weight@x else weight
      if (any(!is.finite(values))) {
        stop(sprintf("%s must contain only finite weights.", label), call. = FALSE)
      }
      if (any(values < 0)) {
        stop(sprintf("%s must contain only non-negative weights.", label), call. = FALSE)
      }
      if (normalized) {
        sums <- if (sparse) Matrix::rowSums(weight) else rowSums(weight)
        normalized <- all(abs(sums - 1) < tolerance)
      }
    }
    if (!normalized) {
      warning(sprintf("The matrices in '%s' are not normalized. Consider normalizing them.",
                      argument), call. = FALSE)
    }
  }
  invisible(expected_dim)
}

#' Check that the chosen weight list covers a model term
#'
#' @details
#' **Callers**
#'
#' - The fitting and simulation entry points after model order normalization.
#'
#' **Contract**
#'
#' - A zero-length optional list selects the default list.
#' @param required Number of spatial-order rows in the normalized term.
#' @param specific_list_length Number of matrices in the optional term-specific weight list.
#' @param default_list_length Number of matrices available from the default list.
#' @param arg_name Name of the term-specific weight argument.
#' @return Invisibly NULL on success. A weight list with insufficient coverage raises an error.
#' @noRd
check_length_of_wlist <- function(required, specific_list_length, default_list_length, arg_name) {
  if(specific_list_length == 0) {
    stopifnot("Too few matrices in wlist" = (default_list_length >= required))
  } else {
    msg <- paste("Too few matrices in", arg_name)
    stopifnot(structure(specific_list_length >= required, msg = msg))
  }
}
