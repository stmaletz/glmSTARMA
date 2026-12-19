# -----------------------------------------------------------------------------
# File: residuals_glmstarma.R
# Purpose: Implement S3 residuals methods for glmSTARMA models
# Author: Steffen Maletz
# Last modified: 2026-12-17
# -----------------------------------------------------------------------------

#' @rdname residuals-glmstarma
#' @name residuals.glmstarma
#' @aliases residuals.glmstarma residuals.dglmstarma
#' @title Residuals of \code{glmstarma} and \code{dglmstarma} Models
#' @description Compute residuals for fitted \code{glmstarma} and \code{dglmstarma} models.
#' @param object A fitted \code{glmstarma} or \code{dglmstarma} object.
#' @param type Type of residuals to compute. Choose \code{"response"} (the default),
#'   \code{"pearson"}, or \code{"deviance"}.
#' @param drop_init Logical. If \code{TRUE}, drop the first \code{max_time_lag} columns
#'   of the mean model.
#' @param ignore_dispersion Logical. Whether to omit the fitted dispersion when
#'   computing Pearson and deviance residuals.
#' @return A matrix with one row per location and one column per retained time point.
#' @details The \code{type} argument specifies the type of residuals to compute:
#' * \code{"response"}: Raw residuals, computed as the difference between observed and fitted values.
#' * \code{"pearson"}: Pearson residuals, defined as \deqn{r_i = \frac{y_i - \mu_i}{\sqrt{V(\mu_i)}}}, where \eqn{V(\mu_i)} is the variance function of the specified family.
#' * \code{"deviance"}: Deviance residuals, defined as
#'   \deqn{r_i = \mathrm{sign}(y_i - \mu_i) \sqrt{d(y_i, \mu_i)},}
#'   where \eqn{d(y_i, \mu_i)} is the unit deviance of the specified family.
#'
#' For families with a multiplicative dispersion parameter \eqn{\phi_i},
#' \code{ignore_dispersion = FALSE} divides Pearson and deviance residuals by
#' \eqn{\sqrt{\phi_i}}. For negative binomial models, this setting uses the
#' negative binomial variance and deviance at the fitted dispersion. The default
#' \code{ignore_dispersion = TRUE} uses the corresponding Poisson quantities.
#' When initial columns are retained and dispersion values cover only the fitted time window, the initial columns use dispersion 1.
#' @examples
#' \donttest{
#' dat <- load_data("chickenpox", directory = tempdir())
#' chickenpox <- dat$chickenpox
#' population_hungary <- dat$population_hungary
#' W_hungary <- dat$W_hungary
#'
#' model_autoregressive <- list(past_obs = rep(1, 7))
#' fit <- glmstarma(chickenpox, model_autoregressive, W_hungary, family = vpoisson("log"),
#'                  covariates = list(population = population_hungary))
#' residuals(fit, type = "deviance")
#'
#' mean_model <- list(past_obs = rep(1, 7))
#' dispersion_model <- list(past_obs = 1)
#' fit2 <- dglmstarma(chickenpox, mean_model, dispersion_model, family = vquasipoisson("log"),
#'                    dispersion_link = "log",
#'                    wlist = W_hungary, 
#'                    covariates_mean = list(population = population_hungary))
#' residuals(fit2, type = "deviance", ignore_dispersion = FALSE)
#' }
#' @exportS3Method stats::residuals
residuals.glmstarma <- function(object, type = c("response", "pearson", "deviance"), drop_init = TRUE, ignore_dispersion = TRUE){
    type <- match.arg(type)
    res <- object$ts - object$fitted.values
    disp <- object$dispersion
    if(is.null(disp)){
        disp <- object$family$dispersion
    }
    if (is.matrix(disp)) {
        if (ncol(disp) == 1L) {
            disp <- drop(disp)
        } else if (ncol(disp) < ncol(res)) {
            # The initial columns have no fitted dispersion values.
            disp <- cbind(matrix(1, nrow(res), ncol(res) - ncol(disp)), disp)
        }
    }
    if(type == "pearson"){
        res <- res / sqrt(object$family$variance(object$fitted.values, disp, ignore_dispersion))
    }
    if(type == "deviance"){
        deviance <- object$family$dev.resids(object$ts, object$fitted.values, disp, ignore_dispersion)
        res <- sign(res) * sqrt(pmax(deviance, 0))
    }
    if(drop_init && object$max_time_lag > 0){
        res <- res[, -seq(object$max_time_lag), drop = FALSE]
    }
    return(res)
}


#' @rdname residuals-glmstarma
#' @exportS3Method stats::residuals
residuals.dglmstarma <- function(object, type = c("response", "pearson", "deviance"), drop_init = TRUE, ignore_dispersion = TRUE){
    type <- match.arg(type)
    res <- object$mean$ts - object$mean$fitted.values
    dispersion_est <- object$dispersion$dispersion_matrix
    if(ncol(dispersion_est) < ncol(object$mean$ts)){
        dispersion_est <- cbind(matrix(1, nrow(object$mean$ts), ncol(object$mean$ts) - ncol(dispersion_est)), dispersion_est)
    }
    if(type == "pearson"){
        res <- res / sqrt(object$mean$family$variance(object$mean$fitted.values, dispersion_est, ignore_dispersion))
    }
    if(type == "deviance"){
        deviance <- object$mean$family$dev.resids(object$mean$ts, object$mean$fitted.values,
                                                 dispersion_est, ignore_dispersion)
        res <- sign(res) * sqrt(pmax(deviance, 0))
    }
    if(drop_init && object$mean$max_time_lag > 0){
        res <- res[, -seq(object$mean$max_time_lag), drop = FALSE]
    }
    return(res)
}

