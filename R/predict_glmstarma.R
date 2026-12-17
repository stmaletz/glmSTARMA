# -----------------------------------------------------------------------------
# File: predict_glmstarma.R
# Purpose: Prepare inputs and dispatch GLM and DGLM forecasts
# Author: Steffen Maletz
# Last modified: 2026-12-17
# -----------------------------------------------------------------------------

#' Validate observations supplied at the start of the forecast
#'
#' @details
#' **Callers**
#'
#' - predict.glmstarma() and predict.dglmstarma() before constructing the native forecast buffers.
#'
#' **Contract**
#'
#' - The columns of newobs occupy the first forecast steps in chronological order.
#' @param newobs Optional numeric matrix of observations already known in the forecast window.
#' @param n.ahead Forecast horizon in time points.
#' @param locations Required number of rows.
#' @param family Distribution used to check the observation support.
#' @return Invisibly NULL on success.
#' @noRd
check_new_observations <- function(newobs, n.ahead, locations, family) {
    if (is.null(newobs)) {
        return(invisible(NULL))
    }
    stopifnot("'newobs' must be a numeric matrix" = is.matrix(newobs) && is.numeric(newobs) && !is.complex(newobs),
              "'newobs' must have one row per location" = nrow(newobs) == locations,
              "'newobs' must have at most n.ahead columns" = ncol(newobs) <= n.ahead,
              "'newobs' must contain only finite observations" = all(is.finite(newobs)),
              "'newobs' contains observations outside the support of the fitted family" = data_family_check(newobs, family))
}

#' Identify how a covariate varies over time and space
#'
#' @details
#' **Callers**
#'
#' - prepare_forecast_covariates() when comparing historical and supplied future covariates.
#' @param x Covariate matrix or a vector from TimeConstant() or SpatialConstant().
#' @return A character key for the recognized representation, or NA for an unsupported representation.
#' @noRd
forecast_covariate_type <- function(x) {
    constant <- attr(x, "const", exact = TRUE)
    if (is.matrix(x) && is.null(constant)) {
        return("matrix")
    }
    if (is.null(dim(x)) && inherits(x, "time_constant") && identical(constant, "time")) {
        return("time_constant")
    }
    if (is.null(dim(x)) && inherits(x, "spatial_constant") && identical(constant, "space")) {
        return("spatial_constant")
    }
    NA_character_
}

#' Match supplied future covariates to the fitted ones
#'
#' @details
#' **Callers**
#'
#' - predict.glmstarma() for its model and predict.dglmstarma() for each component.
#'
#' **Contract**
#'
#' - A named list can select fitted covariates by name. An unnamed list follows the entire fitted order.
#' @param history List of covariates stored in the fitted component.
#' @param future Optional list of values to use during forecasting.
#' @param n.ahead Forecast horizon.
#' @param argument Argument label used in validation errors.
#' @return Historical and future lists with compatible names and representations for the native prediction code.
#' @noRd
prepare_forecast_covariates <- function(history, future, n.ahead, argument) {
    if (is.null(future)) {
        return(list(history = history, future = NULL))
    }
    if (!is.list(future)) {
        stop(sprintf("'%s' must be a list of covariates.", argument), call. = FALSE)
    }
    if (!length(future) && !length(history)) {
        return(list(history = history, future = NULL))
    }

    future_names <- names(future)
    if (is.null(future_names)) {
        if (length(future) != length(history)) {
            stop(sprintf("Unnamed '%s' must contain all fitted covariates in model order.", argument),
                 call. = FALSE)
        }
        positions <- seq_along(history)
        position_names <- paste0("X", positions, recycle0 = TRUE)
        names(history) <- position_names
        names(future) <- position_names
    } else {
        if (anyNA(future_names) || any(!nzchar(future_names)) || anyDuplicated(future_names)) {
            stop(sprintf("'%s' must use non-empty, unique covariate names.", argument), call. = FALSE)
        }
        history_names <- names(history)
        positions <- match(future_names, history_names)
        if (anyNA(positions)) {
            stop(sprintf("'%s' contains unknown covariate names: %s.", argument,
                         paste(future_names[is.na(positions)], collapse = ", ")), call. = FALSE)
        }
        ambiguous <- duplicated(history_names) | duplicated(history_names, fromLast = TRUE)
        if (any(ambiguous[positions])) {
            stop(sprintf("'%s' contains ambiguous covariate names from the fitted model.", argument),
                 call. = FALSE)
        }
    }

    for (i in seq_along(future)) {
        x <- future[[i]]
        original <- history[[positions[i]]]
        label <- sprintf("Covariate '%s' in '%s'", names(future)[i], argument)
        type <- forecast_covariate_type(x)
        if (is.na(type) || !identical(type, forecast_covariate_type(original))) {
            stop(paste(label, "must have the same covariate type as in the fitted model."), call. = FALSE)
        }
        if (!is.numeric(x) || is.complex(x) || !all(is.finite(x))) {
            stop(paste(label, "must contain only finite numeric values."), call. = FALSE)
        }
        if ((type == "matrix" && nrow(x) != nrow(original)) ||
            (type == "time_constant" && length(x) != length(original))) {
            stop(paste(label, "must have the same number of locations as in the fitted model."),
                 call. = FALSE)
        }
        if (n.ahead > 0 && length(x) == 0L) {
            stop(paste(label, "must contain at least one time point."), call. = FALSE)
        }
    }
    list(history = history, future = future)
}

#' @exportS3Method stats::predict
predict.glmstarma <- function(object, n.ahead = 1, type = c("response", "link", "sample"), newobs = NULL, newxreg = NULL){
    check_integer_scalar(n.ahead, "n.ahead", maximum = .Machine$integer.max - ncol(object$ts))
    check_new_observations(newobs, n.ahead, nrow(object$ts), object$family)
    covariates <- prepare_forecast_covariates(object$covariates, newxreg, n.ahead, "newxreg")
    if(!is.null(object$family$copula)){
        if(object$family$copula %in% c("normal", "t")){
            copula_obj <- copula::ellipCopula(object$family$copula, param = object$family$copula_param, dim = object$target_dim)
        } else {
            copula_obj <- copula::archmCopula(object$family$copula, param = object$family$copula_param, dim = object$target_dim)
        }
    } else {
        copula_obj <- NULL
    }
    type <- match.arg(type)
    family <- object$family
    if (type == "sample" && !is.null(object[["dispersion"]])) {
        family$dispersion <- object[["dispersion"]]
    }
    check_family_size(family, nrow(object$ts))
    check_dispersion_dimensions(family$dispersion, nrow(object$ts),
                                if (type == "sample") 1L else NULL)

    glmstarma_predict(n.ahead, type, object$ts, covariates$history, object$model, object$wlist_ar, object$wlist_ma, object$wlist_covariates,
                      family, covariates$future, newobs, object$fitted.values, object$control, object$coefficients_list, copula_obj)
}

#' @exportS3Method stats::predict
predict.dglmstarma <- function(object, n.ahead = 1, type = c("response", "link", "sample"), type_dispersion = c("response", "link"),
                                newobs = NULL, newxreg_mean = NULL, newxreg_dispersion = NULL) {
    check_integer_scalar(n.ahead, "n.ahead", maximum = .Machine$integer.max - ncol(object$mean$ts))
    check_family_size(object$mean$family, nrow(object$mean$ts))
    check_dispersion_dimensions(object$mean$family$dispersion, nrow(object$mean$ts))
    check_new_observations(newobs, n.ahead, nrow(object$mean$ts), object$mean$family)
    mean_covariates <- prepare_forecast_covariates(object$mean$covariates, newxreg_mean, n.ahead, "newxreg_mean")
    dispersion_covariates <- prepare_forecast_covariates(object$dispersion$covariates, newxreg_dispersion,
                                                        n.ahead, "newxreg_dispersion")
    type <- match.arg(type)
    type_dispersion <- match.arg(type_dispersion)
    if(!is.null(object$mean$family$copula)){
        if(object$mean$family$copula %in% c("normal", "t")){
            copula_obj <- copula::ellipCopula(object$mean$family$copula, param = object$mean$family$copula_param, dim = object$target_dim)
        } else {
            copula_obj <- copula::archmCopula(object$mean$family$copula, param = object$mean$family$copula_param, dim = object$target_dim)
        }
    } else {
        copula_obj <- NULL
    }

    dglmstarma_predict(n.ahead, type, type_dispersion, object$mean$ts, object$mean$model, 
                        object$dispersion$model, object$dispersion$pseudo_type, object$mean$family, object$dispersion$family,
                        object$mean$wlist_ar, mean_covariates$history, dispersion_covariates$history, object$dispersion$ts,
                        object$mean$wlist_past_mean, object$mean$wlist_covariates, object$dispersion$wlist_ar,
                        object$dispersion$wlist_past_mean, object$dispersion$wlist_covariates, object$mean$coefficients_list,
                        object$dispersion$coefficients_list, mean_covariates$future, dispersion_covariates$future, newobs, object$mean$fitted.values,
                        object$dispersion$fitted.values, object$control, copula_obj,
                        object$dispersion$link_values)
}

