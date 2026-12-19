# -----------------------------------------------------------------------------
# File: input_validation.R
# Purpose: Validate observations, covariates, family inputs and dimensions
# Author: Steffen Maletz
# Last modified: 2026-12-17
# -----------------------------------------------------------------------------

#' Recognize a non-missing real numeric scalar
#'
#' @details
#' **Callers**
#'
#' - check_integer_scalar() for dimensions and iteration limits.
#' - check_numeric_control() for numeric control arguments.
#'
#' **Contract**
#'
#' - The caller decides whether an infinite value is valid.
#' @param x Value before range or finiteness checks.
#' @return A logical scalar. A length-one matrix and a complex number are outside this contract.
#' @noRd
is_numeric_scalar <- function(x) {
  is.numeric(x) && !is.complex(x) && is.null(dim(x)) && length(x) == 1L && !is.na(x)
}

#' Validate a whole number within inclusive limits
#'
#' @details
#' **Callers**
#'
#' - check_simulation_length() for the retained series and burn-in.
#' - The fit control constructors and both predict() methods for integer limits.
#' @param x Candidate number.
#' @param name Argument label in an error.
#' @param minimum Inclusive lower limit.
#' @param maximum Inclusive upper limit.
#' @return Invisibly NULL on success. Invalid inputs raise an error.
#' @noRd
check_integer_scalar <- function(x, name, minimum = 0, maximum = .Machine$integer.max) {
  if (!is_numeric_scalar(x) || !is.finite(x) || x != floor(x) || x < minimum || x > maximum) {
    stop(sprintf("'%s' must be a single integer between %.0f and %.0f.", name, minimum, maximum),
         call. = FALSE)
  }
}

#' Validate the size of the simulation time axis
#'
#' @details
#' **Callers**
#'
#' - glmstarma.sim() and dglmstarma.sim() before building the native simulation buffers.
#'
#' **Contract**
#'
#' - Both lengths are positive whole numbers. Their sum must fit in an R matrix column count.
#' @param ntime Number of retained time points.
#' @param n_start Number of burn-in time points.
#' @return Invisibly NULL on success.
#' @noRd
check_simulation_length <- function(ntime, n_start) {
  check_integer_scalar(ntime, "ntime", minimum = 1)
  check_integer_scalar(n_start, "n_start", minimum = 1)
  if (ntime > .Machine$integer.max - n_start) {
    stop("ntime + n_start exceeds the maximum matrix column count.", call. = FALSE)
  }
}

#' Validate the number of trials in binomial families
#'
#' @details
#' **Callers**
#'
#' - vbinomial() and vquasibinomial() when building the family.
#' - check_family_size() and data_family_check() after the location count is known.
#' @param size Positive whole trial counts within the R integer range.
#' @param locations Location count, if known. A scalar size is shared across locations.
#' @return Invisibly NULL on success. Invalid counts or lengths raise an error.
#' @noRd
check_binomial_size <- function(size, locations = NULL) {
  if (!is.numeric(size) || !is.vector(size) || !length(size) ||
      any(!is.finite(size)) ||
      any(size < 1 | size > .Machine$integer.max | size != floor(size))) {
    stop("'size' must contain positive integers within the R integer range.", call. = FALSE)
  }
  if (!is.null(locations) && !length(size) %in% c(1L, locations)) {
    stop("'size' must be a scalar or have one value per location.", call. = FALSE)
  }
}

#' Validate supplied dispersion values
#'
#' @details
#' **Callers**
#'
#' - The family constructors before the dimensions of the series are known.
#'
#' **Contract**
#'
#' - check_dispersion_dimensions() checks the alignment once a series or a fitted object supplies its dimensions.
#' @param dispersion Numeric scalar, vector or matrix. NULL requests estimation when supported.
#' @param allow_zero Whether zero is permitted, as in the negative-binomial family.
#' @return Invisibly NULL on success.
#' @noRd
check_dispersion_values <- function(dispersion, allow_zero = FALSE) {
  if (is.null(dispersion)) {
    return(invisible(NULL))
  }
  if (!is.numeric(dispersion) || !length(dispersion) ||
      (!is.null(dim(dispersion)) && !is.matrix(dispersion)) || any(!is.finite(dispersion))) {
    stop("'dispersion' must be a non-empty, finite numeric scalar, vector or matrix.",
         call. = FALSE)
  }
  if (allow_zero) {
    if (any(dispersion < 0)) stop("'dispersion' must be non-negative.", call. = FALSE)
  } else if (any(dispersion <= 0)) {
    stop("'dispersion' must be positive.", call. = FALSE)
  }
}

#' Align the allowed dispersion shape with the series
#'
#' @details
#' **Callers**
#'
#' - glmstarma(), dglmstarma(), both simulation functions and both predict() methods.
#'
#' **Contract**
#'
#' - A vector contains one shared value or one per location.
#' - A matrix has one row per location. A caller may require a single time column for sampling.
#' @param dispersion Dispersion in the family object.
#' @param locations Number of rows in the series.
#' @param time_columns Allowed matrix column counts. NULL accepts any positive column count.
#' @return Invisibly NULL on success. Incompatible dimensions raise an error.
#' @noRd
check_dispersion_dimensions <- function(dispersion, locations, time_columns = NULL) {
  if (is.matrix(dispersion)) {
    if (nrow(dispersion) != locations) {
      stop("'dispersion' must have one row per location.", call. = FALSE)
    }
    if (!ncol(dispersion) || (!is.null(time_columns) && !ncol(dispersion) %in% time_columns)) {
      if (identical(time_columns, 1L)) {
        stop("'dispersion' must be constant in time for sampling.", call. = FALSE)
      }
      expected <- if (is.null(time_columns)) "at least one" else paste(unique(time_columns), collapse = ", ")
      stop(sprintf("'dispersion' must have %s time columns.", expected), call. = FALSE)
    }
  } else if (!is.numeric(dispersion) || !is.null(dim(dispersion)) ||
             !length(dispersion) %in% c(1L, locations)) {
    stop("'dispersion' must be a scalar or have one value per location.", call. = FALSE)
  }
}

#' Check trial counts against the location count
#'
#' @details
#' **Callers**
#'
#' - The fitting, simulation and prediction entry points after resolving the number of locations.
#' @param family Family object with trial counts for binomial and quasi-binomial models.
#' @param locations Number of spatial locations.
#' @return Invisibly NULL on success.
#' @noRd
check_family_size <- function(family, locations) {
  if (family$distribution %in% c("binomial", "quasibinomial")) {
    check_binomial_size(family$size, locations)
  }
}

#' Check observations against the support of the response distribution
#'
#' @details
#' **Callers**
#'
#' - glmstarma() and dglmstarma() for the fitted series.
#' - check_new_observations() for a supplied forecast prefix.
#'
#' **Contract**
#'
#' - Missing or non-finite observations and invalid binomial trial counts raise an error.
#' @param ts Numeric matrix with locations in rows and times in columns.
#' @param family Family object defining the support and any binomial trial counts.
#' @return TRUE if all entries lie in the support and FALSE for an out-of-support value.
#' @noRd
data_family_check <- function(ts, family) {
  if(any(is.na(ts))) {
    stop("Missing data in time series is not supported.")
  }
  if(any(!is.finite(ts))) {
    stop("Non-finite values in time series are not supported.")
  }
  count_dist <- c("poisson", "quasipoisson", "negative_binomial", "binomial", "quasibinomial")
  positive_dist <- c("inverse_gaussian", "gamma")
  upper_bounded_dist <- c("binomial", "quasibinomial")
  if(family$distribution %in% count_dist) {
    if(any(ts != floor(ts)) || any(ts < 0)) {
      return(FALSE)
    }
  }
  if(family$distribution %in% positive_dist) {
    if(any(ts <= 0)) {
      return(FALSE)
    }
  }
  if(family$distribution %in% upper_bounded_dist) {
    n <- family$size
    check_binomial_size(n, nrow(ts))
    if(length(n) == 1) {
      n <- rep(n, nrow(ts))
    }
    res <- sapply(seq(nrow(ts)), function(i) {
      all(ts[i, ] <= n[i])
    })
    if(!all(res)) {
      return(FALSE)
    }
  }
  return(TRUE)
}

#' Check covariate representation and alignment with the series
#'
#' @details
#' **Callers**
#'
#' - glmstarma(), dglmstarma(), glmstarma.sim() and dglmstarma.sim() after normalizing covariate orders.
#'
#' **Contract**
#'
#' - Validate the portion used by the model. The covariate list itself is returned by the model-specification checks.
#' @param covariates Matrices or vectors produced by TimeConstant() or SpatialConstant().
#' @param nobs Required number of time points.
#' @param dim Number of locations.
#' @param family Family object that determines whether covariates must be non-negative.
#' @return Invisibly TRUE on success. Entries beyond the required time window trigger a warning.
#' @noRd
covariate_check <- function(covariates, nobs, dim, family) {
  stopifnot("covariates must be submitted in a list" = is.null(covariates) || is.list(covariates))
  for (cov in covariates) {
    if (inherits(cov, "time_constant")) {
      if (length(cov) != dim) {
        stop("Time constant covariates must have length equal to number of locations.")
      }
    } else if (inherits(cov, "spatial_constant")) {
      if (length(cov) < nobs) {
        stop("Spatial constant covariates must have at least the same number of time-points as ts.")
      }
      if (length(cov) > nobs) {
        warning("Spatial constant covariates have more time-points than ts. Extra values will be ignored.")
        cov <- cov[seq_len(nobs)]
      }
    } else if (is.matrix(cov)) {
      if (nrow(cov) != dim) {
        stop("Covariate matrices must have the same number of locations as ts.")
      }
      if (ncol(cov) < nobs) {
        stop("Covariate matrices must have at least the same number of time-points as ts.")
      }
      if (ncol(cov) > nobs) {
        warning("Covariate matrices have more time-points than required. Extra values will be ignored.")
        cov <- cov[, seq_len(nobs), drop = FALSE]
      }
    } else {
      stop("Covariates must be either matrices or created using TimeConstant or SpatialConstant functions.")
    }

    if (!is.numeric(cov)) {
      kind <- if (is.matrix(cov)) "matrices" else "values"
      stop(sprintf("Covariate %s must be real numeric.", kind))
    }
    if (any(!is.finite(cov))) {
      stop("Covariate values must be finite.")
    }
    if (family$non_negative_parameters && any(cov < 0)) {
      stop("Covariate values must be non-negative for the link-function chosen within this family.")
    }
  }
  invisible(TRUE)
}
