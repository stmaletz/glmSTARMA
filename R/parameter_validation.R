# -----------------------------------------------------------------------------
# File: parameter_validation.R
# Purpose: Validate and align coefficients and initial link values
# Author: Steffen Maletz
# Last modified: 2026-12-17
# -----------------------------------------------------------------------------

#' Place coefficients at active entries of an order matrix
#'
#' @details
#' **Callers**
#'
#' - check_fit_parameters() for optimizer starts and model_and_parameter_check() for simulation parameters.
#'
#' **Contract**
#'
#' - A supplied matrix entry is zeroed with a warning when its order is inactive.
#' @param parameters A coefficient vector in column order or a matrix with the same shape as orders.
#' @param orders Order mask for one term.
#' @return A coefficient matrix with inactive entries set to zero.
#' @noRd
param_check <- function(parameters, orders) {

  if (!is.numeric(parameters)) {
    stop("Parameters must be numeric (vector or matrix).")
  }

  # Keep the matrix layout and zero inactive orders
  if (is.matrix(parameters)) {

    if (!is.matrix(orders)) {
      stop("If parameters are a matrix, orders must also be a matrix.")
    }

    if (!all(dim(parameters) == dim(orders))) {
      stop("Dimensions of parameters and orders do not match.")
    }

    invalid_entries <- (parameters != 0) & (orders == 0)

    if (any(invalid_entries)) {
      warning("Some parameters are non-zero but ignored due to zero orders. These parameters are set to zero.")
      parameters[invalid_entries] <- 0
    }

    return(parameters)
  }

  # Fill the active positions in column order
  if (length(parameters) != sum(orders)) {
    stop("The number of parameters does not match the number of active (non-zero) orders.")
  }

  result <- matrix(0, nrow = nrow(orders), ncol = ncol(orders))
  result[orders != 0] <- parameters

  return(result)
}

#' Check coefficient list names and intercept shape
#'
#' @details
#' **Callers**
#'
#' - check_fit_parameters() during fitting and model_and_parameter_check() during simulation.
#'
#' **Contract**
#'
#' - The intercept has one value for a homogeneous model and one per location for an inhomogeneous model.
#' @param parameters Named list of model coefficient blocks.
#' @param model Model with a resolved intercept type.
#' @param dim Number of locations.
#' @param argument Parameter argument name used in errors.
#' @return Invisibly NULL on success.
#' @noRd
check_parameter_list <- function(parameters, model, dim, argument) {
  keys <- names(parameters)
  if (is.null(keys) || anyNA(keys) || any(!nzchar(keys)) || anyDuplicated(keys)) {
    stop(sprintf("'%s' must be a named list with unique, non-empty names.", argument),
         call. = FALSE)
  }
  unknown <- setdiff(keys, c("intercept", "past_obs", "past_mean", "covariates"))
  if (length(unknown)) {
    stop(sprintf("'%s' contains unknown terms: %s.", argument, paste(unknown, collapse = ", ")),
         call. = FALSE)
  }

  n_intercept <- if (model$intercept == "homogeneous") 1L else dim
  intercept <- parameters[["intercept"]]
  if (is.matrix(intercept) && ncol(intercept) == 1L) {
    intercept <- drop(intercept)
  }
  if (!is.numeric(intercept) || !is.null(dim(intercept)) ||
      length(intercept) != n_intercept || any(!is.finite(intercept))) {
    stop(sprintf("'%s' entry 'intercept' must be a finite numeric vector or column matrix of length %d.",
                 argument, n_intercept), call. = FALSE)
  }
}

#' Check the numeric entries of one coefficient block
#'
#' @details
#' **Callers**
#'
#' - check_fit_parameters() and model_and_parameter_check() before aligning values with their orders.
#' @param values Coefficient vector or matrix.
#' @param argument Name of the containing argument.
#' @param term Name of the model term.
#' @return Invisibly NULL on success.
#' @noRd
check_parameter_values <- function(values, argument, term) {
  if (!is.numeric(values) || (!is.null(dim(values)) && !is.matrix(values)) ||
      any(!is.finite(values))) {
    stop(sprintf("'%s' entry '%s' must be a finite numeric vector or matrix.",
                 argument, term), call. = FALSE)
  }
}

#' Align user-supplied starting coefficients with a normalized fit specification
#'
#' @details
#' **Callers**
#'
#' - glmstarma() and dglmstarma() before handing starts to the native optimizer.
#'
#' **Contract**
#'
#' - A non-list initialization value is forwarded to the existing native initialization path.
#' @param parameters Starting rule or named coefficient list.
#' @param model Model after model_check().
#' @param dim Number of locations.
#' @param argument Control argument name used in errors.
#' @return The starting rule or a list with the intercept vector and active coefficient blocks.
#' @noRd
check_fit_parameters <- function(parameters, model, dim, argument) {
  if (!is.list(parameters)) {
    return(parameters)
  }

  check_parameter_list(parameters, model, dim, argument)
  # coef(..., asList = TRUE) returns the intercept as a column matrix.
  parameters[["intercept"]] <- drop(parameters[["intercept"]])

  for (term in c("past_obs", "past_mean", "covariates")) {
    orders <- model[[term]]
    values <- parameters[[term]]
    if (is.null(orders)) {
      if (length(values)) {
        stop(sprintf("'%s' entry '%s' was supplied for an inactive model term.",
                     argument, term), call. = FALSE)
      }
      next
    }
    check_parameter_values(values, argument, term)
    parameters[[term]] <- tryCatch(
      param_check(values, orders),
      error = function(e) stop(sprintf("'%s' entry '%s': %s",
                                       argument, term, conditionMessage(e)), call. = FALSE)
    )
  }
  parameters
}

#' Check a matrix of starting links for a fit with feedback
#'
#' @details
#' **Callers**
#'
#' - glmstarma() and dglmstarma() after normalizing lag orders.
#'
#' **Contract**
#'
#' - A numeric matrix is interpreted as the initial link history when the model uses feedback.
#' @param initial Initialization rule or a matrix of link values.
#' @param model Normalized model with its autoregressive and feedback lags.
#' @param dim Number of locations.
#' @param argument Control argument name used in errors.
#' @return Invisibly NULL on success.
#' @noRd
check_fit_link_matrix <- function(initial, model, dim, argument) {
  if (!is.matrix(initial) || is.null(model$past_mean)) {
    return(invisible(NULL))
  }
  if (!is.numeric(initial) || any(!is.finite(initial))) {
    stop(sprintf("'%s' must be a finite numeric matrix.", argument), call. = FALSE)
  }
  max_lag <- max(model$past_obs_time_lags, model$past_mean_time_lags)
  check_initial_link_dimensions(initial, dim, max_lag, argument)
}

#' Verify the dimensions of an explicit link history
#'
#' @details
#' **Callers**
#'
#' - check_fit_link_matrix() during fitting.
#' - glmstarma.sim() and dglmstarma.sim() using the maximum lag in their simulation models.
#' @param initial Matrix of starting links or a named initialization rule.
#' @param dim Required location count.
#' @param max_lag Required history length in time points.
#' @param argument Argument name used in errors.
#' @return Invisibly NULL on success. Only matrix inputs are checked here.
#' @noRd
check_initial_link_dimensions <- function(initial, dim, max_lag, argument = "init_link") {
  if (is.matrix(initial) && (nrow(initial) != dim || ncol(initial) != max_lag)) {
    stop(sprintf("'%s' must have %d rows and %d columns.", argument, dim, max_lag),
         call. = FALSE)
  }
}
