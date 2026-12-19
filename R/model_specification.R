# -----------------------------------------------------------------------------
# File: model_specification.R
# Purpose: Normalize model terms and lag orders before fitting or simulation
# Author: Steffen Maletz
# Last modified: 2026-12-17
# -----------------------------------------------------------------------------

#' Normalize one lagged term to an active-order matrix
#'
#' @details
#' **Callers**
#'
#' - model_check() for the fitted model and model_and_parameter_check() for simulation.
#' - check_covariate_orders() to align spatial orders with covariate columns.
#'
#' **Contract**
#'
#' - Inactive lag columns and unused trailing spatial orders are dropped.
#' - A term with no active orders has NULL for both returned fields.
#' @param orders Maximum spatial order by lag, or a binary or logical matrix of selected orders.
#' @param time_lags Distinct positive lags, or NULL for consecutive lags starting at one.
#' @return A list of spatial-order rows and active lag columns, with their corresponding lags.
#' @noRd
check_orders <- function(orders, time_lags) {

  # Accepted input forms
  if (!is.numeric(orders) && !is.logical(orders)) {
    stop("Model orders must be numeric or logical.")
  }

  if (!is.vector(orders) && !is.matrix(orders)) {
    stop("Model orders must be a vector or matrix.")
  }

  if (!is.null(time_lags)) {
    if (!is.numeric(time_lags) || is.complex(time_lags) || !is.null(dim(time_lags)) ||
        any(!is.finite(time_lags)) ||
        any(time_lags < 1 | time_lags > .Machine$integer.max | time_lags != floor(time_lags))) {
      stop("Time lags must be a numeric vector of positive integers within the R integer range.")
    }
    if (anyDuplicated(time_lags)) stop("Time lags must be unique.")
  }

  # Expand a vector of maximum spatial orders
  if (is.vector(orders)) {

    if (is.null(time_lags)) {
      time_lags <- seq_len(length(orders))
    } else if (length(time_lags) != length(orders)) {
      stop("Length of time_lags does not match the number of orders.")
    }

    if (any(!is.na(orders) & orders < -1)) {
      stop("Model orders must be NA or >= -1.")
    }

    orders <- floor(orders)
    orders[is.na(orders)] <- -1L

    valid <- orders >= 0L
    orders <- orders[valid]
    time_lags <- time_lags[valid]

    if (!length(orders)) {
      return(list(orders = NULL, time_lags = NULL))
    }
    max_order <- max(orders)

    order_matrix <- outer(0:max_order, orders, FUN = function(i, j) as.integer(i <= j))

  } else {
    # Keep the selected spatial and temporal orders

    if (is.null(time_lags)) {
      time_lags <- seq_len(ncol(orders))
    } else if (length(time_lags) != ncol(orders)) {
      stop("Length of time_lags does not match the number of columns in orders.")
    }

    if (!all(orders == 0 | orders == 1)) {
      stop("Orders must be binary (0/1) or logical.")
    }

    orders <- 1L * orders # Coerce to integer if logical

    # Remove zero columns
    keep_cols <- colSums(orders) > 0
    if (!any(keep_cols)) {
      return(list(orders = NULL, time_lags = NULL))
    }
    orders <- orders[, keep_cols, drop = FALSE]
    time_lags <- time_lags[keep_cols]

    # Remove trailing zero rows
    last_nonzero <- max(row(orders)[orders == 1], na.rm = TRUE)
    order_matrix <- orders[seq_len(last_nonzero), , drop = FALSE]
  }

  # Label spatial orders and time lags used by coefficient summaries
  rownames(order_matrix) <- paste0("s_", seq_len(nrow(order_matrix)) - 1L)
  colnames(order_matrix) <- paste0("t_", time_lags)

  list(orders = order_matrix, time_lags = time_lags)
}

#' Align supplied covariates with the selected spatial orders
#'
#' @details
#' **Callers**
#'
#' - model_check() during fitting and model_and_parameter_check() before simulation.
#'
#' **Contract**
#'
#' - Simulation uses the original dimensions and columns to align coefficients after dropping inactive terms.
#' @param orders Spatial orders by covariate. NULL with data selects order zero.
#' @param covariates Covariate list in original or already filtered order.
#' @return A list with the active order matrix and covariates. It also records the original dimensions and selected columns when orders are present.
#' @noRd
check_covariate_orders <- function(orders, covariates) {
  if (is.null(orders) && length(covariates)) {
    orders <- rep(0, length(covariates))
  }
  if (is.null(orders)) {
    return(list(orders = NULL, covariates = covariates))
  }

  checked <- check_orders(orders, NULL)
  columns <- checked$time_lags
  if (length(columns) && !length(covariates)) {
    stop("Covariate data must be supplied for active covariate orders.", call. = FALSE)
  }
  original_columns <- if (is.matrix(orders)) ncol(orders) else length(orders)
  if (length(covariates)) {
    if (length(covariates) == original_columns) {
      covariates <- covariates[columns]
    } else if (length(covariates) != length(columns)) {
      stop("Model orders for covariates do not match the number of covariates.")
    }

    if (length(covariates)) {
      covariate_names <- names(covariates)
      if (is.null(covariate_names)) covariate_names <- rep("", length(columns))
      unnamed <- which(covariate_names == "")
      covariate_names[unnamed] <- paste0("X", columns[unnamed])
      names(covariates) <- covariate_names
      colnames(checked$orders) <- covariate_names
    }
  }

  original_rows <- if (is.matrix(orders)) nrow(orders) else nrow(checked$orders)
  list(orders = checked$orders, covariates = covariates, columns = columns,
       original_dim = c(original_rows, original_columns))
}

#' Prepare a model specification for fitting
#'
#' @details
#' **Callers**
#'
#' - glmstarma() for its model and dglmstarma() for each model component.
#'
#' **Contract**
#'
#' - The intercept defaults to homogeneous. Active feedback requires an active past-observation term.
#' @param model Model terms before normalizing their spatial orders and time lags.
#' @param covariates Covariate list supplied for this component.
#' @return The normalized model and its aligned covariates.
#' @noRd
model_check <- function(model, covariates) {

  if (!is.list(model)) {
    stop("'model' must be a list.")
  }

  # Resolve the intercept type
  model$intercept <- match.arg(model$intercept, c("homogeneous", "inhomogeneous"))

  for (term in c("past_obs", "past_mean")) {
    lag_name <- paste0(term, "_time_lags")
    orders <- model[[term]]
    checked <- if (!is.null(orders)) check_orders(orders, model[[lag_name]]) else NULL
    model[[term]] <- checked$orders
    model[[lag_name]] <- checked$time_lags
  }
  if (is.null(model[["past_obs"]]) && !is.null(model[["past_mean"]])) {
    stop("Models without regression on past observations are not identifiable.")
  }

  # Align covariates with the active spatial orders
  cov <- check_covariate_orders(model$covariates, covariates)
  model$covariates <- cov$orders
  list(model = model, covariates = cov$covariates)
}

#' Prepare a simulation model together with its coefficients
#'
#' @details
#' **Callers**
#'
#' - glmstarma.sim() once and dglmstarma.sim() for its mean and dispersion components.
#'
#' **Contract**
#'
#' - Align the data and coefficients together when normalization removes inactive covariate columns.
#' @param model Model specification with an explicit intercept type.
#' @param parameters Named coefficient list before aligning active orders.
#' @param dim Number of locations.
#' @param covariates Covariate list for this component.
#' @param argument Parameter argument name used in messages.
#' @return A list with the normalized model, aligned parameter matrices and retained covariates.
#' @noRd
model_and_parameter_check <- function(model, parameters, dim, covariates, argument) {

  # Validate the intercept and supplied coefficient blocks
  if (!is.list(model)) stop("'model' must be a list.")
  if (is.null(model$intercept)) stop("Intercept specification is missing in the model.")

  model$intercept <- match.arg(model$intercept, c("homogeneous", "inhomogeneous"))

  check_parameter_list(parameters, model, dim, argument)
  for (term in c("past_obs", "past_mean", "covariates")) {
    values <- parameters[[term]]
    if (!is.null(values)) {
      check_parameter_values(values, argument, term)
    }
    if (is.null(model[[term]]) && !(term == "covariates" && length(covariates))) {
      if (length(values)) {
        stop(sprintf("'%s' entry '%s' was supplied for an omitted model term.",
                     argument, term), call. = FALSE)
      }
      parameters[[term]] <- NULL
    }
  }

  # Align one lag or covariate term with its coefficient block
  process_orders_and_parameters <- function(check, param, name) {
    new_order <- check$orders
    new_time_lags <- check$time_lags
    if (is.null(new_order)) {
      if (any(param != 0)) {
        warning(sprintf("Non-zero '%s' parameters are ignored because the term has no active orders.", name),
                call. = FALSE)
      }
      return(list(order = NULL, time_lags = NULL, param = NULL))
    }
    if (is.null(param)) {
      stop(sprintf("'%s' entry '%s' is required for an active model term.",
                   argument, name), call. = FALSE)
    }
    new_param <- param_check(param, new_order)

    rownames(new_param) <- rownames(new_order)
    colnames(new_param) <- colnames(new_order)

    return(list(order = new_order, time_lags = new_time_lags, param = new_param))
  }

  for (term in c("past_obs", "past_mean")) {
    lag_name <- paste0(term, "_time_lags")
    orders <- model[[term]]
    checked <- NULL
    if (!is.null(orders)) {
      checked <- process_orders_and_parameters(check_orders(orders, model[[lag_name]]),
                                                parameters[[term]], term)
      parameters[[term]] <- checked$param
    }
    model[[term]] <- checked$order
    model[[lag_name]] <- checked$time_lags
  }
  if (is.null(model[["past_obs"]]) && !is.null(model[["past_mean"]])) {
    stop("Autoregressive part (past_obs) is required in the model.")
  }

  # Match coefficients to the retained covariate columns
  cov <- check_covariate_orders(model$covariates, covariates)
  checked <- NULL
  if (!is.null(model[["covariates"]]) || length(covariates)) {
    param <- parameters$covariates
    if (!is.null(cov$orders) && is.matrix(param) &&
        identical(dim(param), cov$original_dim) &&
        !identical(dim(param), dim(cov$orders))) {
      rows <- seq_len(nrow(cov$orders))
      active <- matrix(0L, nrow(param), ncol(param))
      active[rows, cov$columns] <- cov$orders
      param <- param_check(param, active)[rows, cov$columns, drop = FALSE]
    }
    checked <- process_orders_and_parameters(cov, param, "covariates")
    parameters$covariates <- checked$param
  }
  model$covariates <- checked$order

  list(model = model, parameters = parameters, covariates = cov$covariates)
}
