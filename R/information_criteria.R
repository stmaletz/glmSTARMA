# -----------------------------------------------------------------------------
# File: information_criteria.R
# Purpose: Compute log-likelihood, AIC, BIC and QIC for model fits
# Author: Steffen Maletz
# Last modified: 2026-12-17
# -----------------------------------------------------------------------------

#' @name information_criteria
#' @title Information Criteria for \code{glmstarma} and \code{dglmstarma} Objects
#' @description Compute AIC, BIC, and QIC and (Quasi-)log-likelihood for \code{glmstarma} and \code{dglmstarma} objects.
#' @param object An object of class \code{glmstarma} or \code{dglmstarma}
#' @param ... For AIC and BIC, additional fitted models of class \code{glmstarma}
#'   or \code{dglmstarma}; otherwise additional arguments for method compatibility.
#' @param k Numeric scalar giving the AIC penalty per parameter. Default is 2.
#' @param adjust Logical; if \code{TRUE} (default), the (quasi-)log-likelihood is adjusted for the effective sample size. See Details.
#' @details
#' During model fitting, the (quasi-)log-likelihood is computed only on the last \code{n_eff} time-points, where \code{n_eff = n - max_time_lag_mean - max_time_lag_dispersion}.
#' Here \code{n} is the total number of time-points, \code{max_time_lag_mean} the maximum temporal lag in the mean model, and \code{max_time_lag_dispersion} the maximum temporal lag in the dispersion model (for \code{dglmstarma} objects).
#' If no dispersion model is present (class \code{glmstarma}), \code{max_time_lag_dispersion} is zero.
#'
#' To be more specific the (quasi-)log-likelihood calculated during model estimation is given by
#' \deqn{\ell(\mathbf{\theta}) = \sum_{t = \tau}^n \sum_{i = 1}^p \ell_{i, t}(\mathbf{\theta}),}
#' where \eqn{\ell_{i, t}(\mathbf{\theta})} denotes the (quasi-)log-likelihood of the observation at location \eqn{i} at time \eqn{t},
#' and \eqn{\tau = n - n_{\mathrm{eff}}}.
#'
#' This calculation of the (quasi-)log-likelihood introduces bias when comparing models of different temporal orders.
#' If \code{adjust = TRUE}, the (quasi-)log-likelihood is rescaled to \code{n} observations by multiplying with \eqn{n / n_{\mathrm{eff}}}, before calculating the AIC, BIC, QIC or (quasi)-log-likelihood.
#'
#' The log-likelihood methods return objects of class \code{logLik}.
#' The AIC and BIC methods pass \code{adjust} to \code{logLik()} and delegate
#' the calculation to the standard \code{stats} methods, including comparisons
#' of several models. The \code{df} attribute counts all estimated
#' coefficients (mean and dispersion coefficients for \code{dglmstarma}).
#' The \code{nobs} attribute is the effective number of location-time observations,
#' \eqn{p n_{\mathrm{eff}}}, for both values of \code{adjust}. BIC uses this
#' effective sample size in its penalty, including when the likelihood is rescaled.
#' To use the unadjusted likelihood, call \code{AIC(fit, adjust = FALSE)}
#' or \code{BIC(fit, adjust = FALSE)}. Supply \code{k} and \code{adjust} by name.
#' When comparing several models, \code{adjust} applies to all of them.
#' The rescaling does not replace the requirement to compare models on the same data.
#' For quasi-likelihood fits, the interpretation of likelihood-based information
#' criteria requires care; see also \code{\link{QIC}}.
#' @return \code{logLik()} returns a numeric scalar of class \code{logLik}, with
#' attributes \code{df} (number of estimated coefficients) and \code{nobs}
#' (effective number of location-time observations). The \code{AIC()}
#' and \code{BIC()} methods return a numeric value for one model or a data frame
#' with columns \code{df} and \code{AIC} or \code{BIC} for several models.
#' @seealso \code{\link{AIC}}, \code{\link{BIC}}, \code{\link{logLik}}, \code{\link{QIC}}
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
#' AIC(fit)
#' BIC(fit)
#' logLik(fit)
#' AIC(fit, adjust = FALSE)
#' BIC(fit, adjust = FALSE)
#' QIC(fit)
#'
#' mean_model <- list(past_obs = rep(1, 7))
#' dispersion_model <- list(past_obs = 1)
#' fit2 <- dglmstarma(chickenpox, mean_model, dispersion_model, family = vquasipoisson("log"),
#'                    dispersion_link = "log",
#'                    wlist = W_hungary,
#'                    covariates_mean = list(population = population_hungary))
#' AIC(fit2)
#' BIC(fit2)
#' logLik(fit2)
#' QIC(fit2)
#' }
NULL

#' @rdname information_criteria
#' @exportS3Method stats::AIC
AIC.glmstarma <- function(object, ..., k = 2, adjust = TRUE) {
    if (missing(...)) return(stats::AIC(stats::logLik(object, adjust = adjust), k = k))
    fits <- list(object, ...)
    if (!all(vapply(fits, inherits, logical(1), what = c("glmstarma", "dglmstarma")))) {
        stop("Supply 'k' and 'adjust' by name.", call. = FALSE)
    }
    ll <- lapply(fits, stats::logLik, adjust = adjust)
    n <- vapply(ll, function(x) attr(x, "nobs"), numeric(1))
    if (any(n != n[1L])) warning("models are not all fitted to the same number of observations")
    data.frame(
        df = vapply(ll, function(x) attr(x, "df"), integer(1)),
        AIC = vapply(ll, stats::AIC, numeric(1), k = k),
        row.names = make.unique(vapply(as.list(substitute(list(object, ...)))[-1L],
                                      deparse1, character(1)))
    )
}

#' @rdname information_criteria
#' @exportS3Method stats::AIC
AIC.dglmstarma <- AIC.glmstarma

#' @rdname information_criteria
#' @exportS3Method stats::BIC
BIC.glmstarma <- function(object, ..., adjust = TRUE) {
    if (missing(...)) return(stats::BIC(stats::logLik(object, adjust = adjust)))
    ll <- lapply(list(object, ...), stats::logLik, adjust = adjust)
    n <- vapply(ll, function(x) attr(x, "nobs"), numeric(1))
    if (any(n != n[1L])) warning("models are not all fitted to the same number of observations")
    data.frame(
        df = vapply(ll, function(x) attr(x, "df"), integer(1)),
        BIC = vapply(ll, stats::BIC, numeric(1)),
        row.names = make.unique(vapply(as.list(substitute(list(object, ...)))[-1L],
                                      deparse1, character(1)))
    )
}

#' @rdname information_criteria
#' @exportS3Method stats::BIC
BIC.dglmstarma <- BIC.glmstarma

#' @name QIC
#' @rdname QIC
#' @title Quasi Information Criterion (QIC) for \code{glmstarma} and \code{dglmstarma} Objects
#'
#' @description Generic function to compute the QIC (Pan, 2001), a model selection criterion
#' commonly used for Generalized Estimating Equations (GEE) and related models.
#'
#' @param object Object of class \code{glmstarma} or \code{dglmstarma}.
#' @param adjust Logical; if \code{TRUE} (default), an adjustment for the temporal orders of the model is applied to the likelihood. See Details.
#' @param ... Additional arguments passed to specific methods.
#' @return A numeric value for the QIC.
#' @details
#' The quasi information criterion (QIC) has been proposed by Pan (2001) as alternative to Akaike's information criterion (AIC) which is properly adjusted for regression analysis based on the generalized estimating equations (GEE).
#' It is defined as
#' \deqn{QIC = -2 \cdot \ell + 2 \cdot \left(\mathrm{trace}(G_{\mu}^{-1} H_{\mu}) + \mathrm{trace}(G_{\phi}^{-1} H_{\phi})\right),}
#' where \eqn{\ell} is the (quasi-)log-likelihood of the estimated model, \eqn{G_{\mu}} is the expected information matrix of the regression parameters of the mean model, and \eqn{H_{\mu}} the empirical covariance matrix of the regression parameters of the mean model.
#' Similarly, \eqn{G_{\phi}} and \eqn{H_{\phi}} denote the corresponding matrices for the dispersion model (only for \code{dglmstarma} objects). For \code{glmstarma} objects, the second term reduces to \eqn{\mathrm{trace}(G_{\mu}^{-1} H_{\mu})}.
#'
#' For more details on the calculation of \eqn{G} and \eqn{H}, see \link{sandwich_variance}
#'
#'
#' During model estimation, the (quasi-)log-likelihood is computed only on the last \code{n_eff} time-points, where \code{n_eff = n - max_time_lag_mean - max_time_lag_dispersion}.
#' Here \code{n} is the total number of time-points, \code{max_time_lag_mean} the maximum temporal lag in the mean model, and \code{max_time_lag_dispersion} the maximum temporal lag in the dispersion model (for \code{dglmstarma} objects).
#' If no dispersion model is present (class \code{glmstarma}), \code{max_time_lag_dispersion} is zero.
#'
#' To be more specific the (quasi-)log-likelihood calculated during model estimation is given by
#' \deqn{\ell(\mathbf{\theta}) = \sum_{t = \tau}^n \sum_{i = 1}^p \ell_{i, t}(\mathbf{\theta}),}
#' where \eqn{\ell_{i, t}(\mathbf{\theta})} denotes the (quasi-)log-likelihood of the observation at location \eqn{i} at time \eqn{t},
#' and \eqn{\tau = n - n_{\mathrm{eff}}}.
#'
#' This calculation of the (quasi-)log-likelihood introduces bias when comparing models of different temporal orders.
#' If \code{adjust = TRUE}, the (quasi-)log-likelihood is rescaled to \code{n} observations by multiplying with \eqn{n / n_{\mathrm{eff}}}, before calculating the QIC.
#'
#' @seealso \code{\link{AIC}}, \code{\link{BIC}}, \code{\link{logLik}}, \code{\link{information_criteria}}
#' @references
#' Pan, W. (2001). Akaike's Information Criterion in Generalized Estimating Equations.
#' \emph{Biometrics}, 57(1), 120–125. \doi{10.1111/j.0006-341X.2001.00120.x}
#'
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
#' QIC(fit)
#'
#' mean_model <- list(past_obs = rep(1, 7))
#' dispersion_model <- list(past_obs = 1)
#' fit2 <- dglmstarma(chickenpox, mean_model, dispersion_model, family = vquasipoisson("log"),
#'                    dispersion_link = "log",
#'                    wlist = W_hungary,
#'                    covariates_mean = list(population = population_hungary))
#' QIC(fit2)
#' }
#' @export
QIC <- function(object, ...) UseMethod("QIC")

#' @rdname QIC
#' @exportS3Method glmSTARMA::QIC
QIC.glmstarma <- function(object, adjust = TRUE, ...) {
    if (adjust) {
        return(object$qic)
    } else {
        ll_weight <- ifelse(adjust, 1, object$n_obs_effective / ncol(object$ts))
        return(object$qic + 2 * object$log_likelihood - 2 * ll_weight * object$log_likelihood)
    }
}

#' @rdname QIC
#' @exportS3Method glmSTARMA::QIC
QIC.dglmstarma <- function(object, adjust = TRUE, ...) {
    if(adjust){
        return(object$qic)
    } else {
        n_obs_effective <- ncol(object$mean$ts) - (object$mean$max_time_lag + object$dispersion$max_time_lag)
        ll_weight <- n_obs_effective / ncol(object$mean$ts)
        return(object$qic + 2 * object$total_log_likelihood - 2 * ll_weight * object$total_log_likelihood)
    }
}

#' @rdname information_criteria
#' @exportS3Method stats::logLik
logLik.glmstarma <- function(object, adjust = TRUE, ...) {
    if (!is.logical(adjust) || length(adjust) != 1L || is.na(adjust)) {
        stop("'adjust' must be TRUE or FALSE.", call. = FALSE)
    }
    ll <- object$log_likelihood
    if (!adjust) {
        ll <- ll * object$n_obs_effective / ncol(object$ts)
    }
    structure(as.numeric(ll), class = "logLik",
              df = length(stats::coef(object)),
              nobs = nrow(object$ts) * object$n_obs_effective)
}

#' @rdname information_criteria
#' @exportS3Method stats::logLik
logLik.dglmstarma <- function(object, adjust = TRUE, ...) {
    if (!is.logical(adjust) || length(adjust) != 1L || is.na(adjust)) {
        stop("'adjust' must be TRUE or FALSE.", call. = FALSE)
    }
    n_eff <- ncol(object$mean$ts) - object$mean$max_time_lag -
        object$dispersion$max_time_lag
    ll <- object$total_log_likelihood
    if (!adjust) {
        ll <- ll * n_eff / ncol(object$mean$ts)
    }
    structure(as.numeric(ll), class = "logLik",
              df = length(stats::coef(object)),
              nobs = nrow(object$mean$ts) * n_eff)
}
