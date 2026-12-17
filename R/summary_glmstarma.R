# -----------------------------------------------------------------------------
# File: summary_glmstarma.R
# Purpose: Summarize fitted coefficients, uncertainty and information criteria
# Author: Steffen Maletz
# Last modified: 2026-12-17
# -----------------------------------------------------------------------------

#' Build labels for active spatial and temporal coefficient positions
#'
#' @details
#' **Callers**
#'
#' - coefficient_labels() for the feedback and past-observation terms.
#' @param mat Binary order matrix.
#' @param rowlab Spatial labels for the rows.
#' @param collab Lag labels for the columns.
#' @param prefix Term name used in the display label.
#' @return A character vector in the column order of the active matrix entries.
#' @noRd
get_param_names <- function(mat, rowlab, collab, prefix) {
  if (!is.null(mat) && nrow(mat) > 0) {
    idx <- which(mat == 1, arr.ind = TRUE)
    apply(idx, 1, function(i) {
      paste0(prefix, "_{", rowlab[i[1]], ", ", collab[i[2]], "}")
    })
  } else {
    character(0)
  }
}

#' Build the display order for coefficient labels in a fit summary
#'
#' @details
#' **Callers**
#'
#' - fit_coefficient_table() for optimized components.
#' - summary.dglmstarma() for the moment estimate of constant dispersion.
#' @param model Normalized model specification.
#' @param coefficients Stored coefficient blocks.
#' @param locations Location count used for location-specific intercept labels.
#' @return A character vector in intercept, feedback, past-observation and covariate order.
#' @noRd
coefficient_labels <- function(model, coefficients, locations) {
  labels <- if (model$intercept == "homogeneous") {
    "(Intercept)"
  } else {
    paste0("(Intercept ", seq(locations), ")")
  }
  labels <- c(labels,
              get_param_names(model$past_mean, rownames(model$past_mean),
                              colnames(model$past_mean), "past_mean"),
              get_param_names(model$past_obs, rownames(model$past_obs),
                              colnames(model$past_obs), "past_obs"))
  if (!is.null(coefficients$covariates) && nrow(coefficients$covariates) > 0) {
    indices <- which(model$covariates == 1, arr.ind = TRUE)
    covariate_labels <- apply(indices, 1, function(index) {
      paste0(colnames(model$covariates)[index[2]], "_{",
             rownames(model$covariates)[index[1]], "}")
    })
    labels <- c(labels, covariate_labels)
  }
  labels
}

#' Summarize estimates and their uncertainty for one fitted component
#'
#' @details
#' **Callers**
#'
#' - summary.glmstarma() and summary.dglmstarma() for their optimized components.
#'
#' **Contract**
#'
#' - The same row ordering is applied to coefficient estimates and standard errors.
#' - The moment estimate of constant dispersion has a separate test in summary.dglmstarma().
#' @param fit Component with coefficients, normalized terms, family and sandwich variance.
#' @param locations Total number of locations.
#' @param estimates Coefficient estimates in the native storage order.
#' @return A data frame of estimates, standard errors, z statistics and p-values.
#' @noRd
fit_coefficient_table <- function(fit, locations, estimates = fit$coefficients) {
  model <- fit$model
  coefficients <- fit$coefficients_list
  labels <- coefficient_labels(model, coefficients, locations)
  standard_errors <- sqrt(diag(fit$variance_estimation) / fit$n_obs_effective)
  if (!is.null(coefficients$past_mean) && length(coefficients$past_mean) > 0) {
    # Move the intercept ahead of the feedback coefficients for display.
    n_feedback <- sum(model$past_mean)
    n_intercept <- if (model$intercept == "homogeneous") 1 else locations
    parameter_order <- c((n_feedback + 1):(n_feedback + n_intercept), 1:n_feedback,
                         (n_feedback + n_intercept + 1):length(estimates))
    estimates <- estimates[parameter_order]
    standard_errors <- standard_errors[parameter_order]
  }

  z_values <- estimates / standard_errors
  p_values <- 2 * stats::pnorm(abs(z_values), lower.tail = FALSE)
  if (fit$family$non_negative_parameters) {
    p_values <- p_values / 2
  }
  table <- data.frame(Estimate = estimates, `Std. Error` = standard_errors,
                      `z value` = z_values, `Pr(>|z|)` = p_values, row.names = labels)
  names(table) <- c("Estimate", "Std. Error", "z value", "Pr(>|z|)")
  table
}

#' @rdname summary.glmstarma
#' @title Summarize \code{glmstarma} Model Results
#'
#' @description This functions summarizes the model fit of a glmstarma model
#'
#' @param object An object of class \code{glmstarma}
#' @param ... Additional arguments passed to specific methods.
#' @return An object of class \code{summary.glmstarma} which contains the following elements
#'   * call: The function call to fit the model
#'   * coefficients: The estimated coefficients of the model with approximate standard errors, z- and p-values. See details.
#'   * distribution: The marginal distribution of the conditional observations.
#'   * link: The link-function used to connect the conditional mean with the linear process.
#'   * dispersion: The dispersion parameter of the conditional distribution
#'   * estimate_dispersion: logical value indicating whether \code{dispersion} was estimated (\code{TRUE}) or fixed by the distribution or user (\code{FALSE})
#'   * df: Number of estimated coefficients in the model
#'   * log_likelihood: The quasi-log-likelihood of the estimated model. See details.
#'   * aic: Akaike Information Criterion of the estimated model, see \link{information_criteria} with \code{adjust = TRUE}.
#'   * bic: Bayesian Information Criterion of the estimated model, see \link{information_criteria} with \code{adjust = TRUE}.
#'   * qic: Quasi Information Criterion of the estimated model, see \link{QIC} with \code{adjust = TRUE}.
#' @details  Standard errors, z-values and p-values are computed assuming asymptotic normality of the parameter estimation. The variance estimation is based on the sandwich estimator to adjust for quasi-maximum-likelihood estimation.
#'
#' If the model requires non-negative parameters, the p-values are adjusted accordingly. Note that this adjustment is only valid for testing single parameters against the null hypothesis of being zero.
#' If multiple parameters are tested simultaneously, or a linear combination of them, a different adjustment is necessary.
#' @seealso [glmstarma], [logLik], [AIC], [BIC], [QIC], [information_criteria]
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
#' summary(fit)
#' }
#' @exportS3Method base::summary
summary.glmstarma <- function(object, ...) {
  estimates <- stats::coef(object)
  if (length(estimates) == 0) {
    return(structure(list(call = object$call), class = "summary.glmstarma"))
  }

  family <- object$family
  coefficients <- fit_coefficient_table(object, object$target_dim, estimates)
  dispersion <- if (is.null(object$dispersion)) family$dispersion else object$dispersion
  summary_list <- list(
    call = object$call,
    coefficients = coefficients,
    distribution = family$distribution,
    link = family$link,
    dispersion = dispersion,
    estimate_dispersion = family$estimate_dispersion,
    df = nrow(coefficients),
    log_likelihood = object$log_likelihood,
    aic = object$aic,
    bic = object$bic,
    qic = object$qic
  )
  class(summary_list) <- "summary.glmstarma"
  return(summary_list)
}


#' @rdname summary.dglmstarma
#' @title Summarize \code{dglmstarma} Model Results
#'
#' @description This functions summarizes the model fit of a dglmstarma model.
#'
#' @param object An object of class \code{dglmstarma}
#' @param phi Numeric value indicating the null hypothesis value for the dispersion parameter test. Default is 1.
#' @param alternative Character string specifying the alternative hypothesis for the dispersion parameter test. Must be one of "two.sided" (default), "less" or "greater".
#' @param ... Additional arguments passed to specific methods.
#' @return An object of class \code{summary.dglmstarma} which contains the following elements
#'   * call: The function call to fit the model
#'   * coefficients_mean: The estimated coefficients of the mean model with approximate standard errors, z- and p-values. See details.
#'   * coefficients_dispersion: The estimated coefficients of the dispersion model with approximate standard errors, z- and p-values. See details.
#'   * distribution: The marginal distribution of the conditional observations.
#'   * link: The link-function used to connect the conditional mean with the linear process of the mean model.
#'   * dispersion_link: The link-function used to connect the dispersion with the linear process of the dispersion model.
#'   * dispersion_disp_parameter: The dispersion parameter of the dispersion family
#'   * df_mean: Number of estimated coefficients in the mean model
#'   * df_dispersion: Number of estimated coefficients in the dispersion model
#'   * log_likelihood: The quasi-log-likelihood of the estimated model. See details.
#'   * aic: Akaike Information Criterion of the estimated model, see \link{information_criteria} with \code{adjust = TRUE}.
#'   * bic: Bayesian Information Criterion of the estimated model, see \link{information_criteria} with \code{adjust = TRUE}.
#'   * qic: Quasi Information Criterion of the estimated model, see \link{QIC} with \code{adjust = TRUE}.
#' @details  Standard errors, z-values and p-values are computed assuming asymptotic normality of the parameter estimation. The variance estimation is based on the sandwich estimator to adjust for quasi-maximum-likelihood estimation.
#' If the model requires non-negative parameters, the p-values are adjusted accordingly. Note that this adjustment is only valid for testing single parameters against the null hypothesis of being zero.
#' If multiple parameters are tested simultaneously, or a linear combination of them, a different adjustment is necessary.
#' 
#' If the dispersion model is constant, i.e. it is only an intercept model, a test is performed to test whether the estimated dispersion parameter is significantly different from the null hypothesis value \code{phi}.
#' The alternative hypothesis can be specified via the \code{alternative} argument. This can be useful to test for overdispersion or underdispersion in the data.
#' @seealso [dglmstarma], [summary.glmstarma]
#' @examples
#' \donttest{
#' dat <- load_data("chickenpox", directory = tempdir())
#' chickenpox <- dat$chickenpox
#' population_hungary <- dat$population_hungary
#' W_hungary <- dat$W_hungary
#' mean_model <- list(past_obs = rep(1, 7))
#' dispersion_model <- list(past_obs = 1)
#' fit <- dglmstarma(chickenpox, mean_model, dispersion_model, family = vquasipoisson("log"),
#'                    dispersion_link = "log", wlist = W_hungary, 
#'                    covariates_mean = list(population = population_hungary))
#' summary(fit)
#' }
#' @exportS3Method base::summary
summary.dglmstarma <- function(object, phi = 1, alternative = c("two.sided", "less", "greater"), ...) {
  mean_fit <- object$mean
  dispersion_fit <- object$dispersion
  if (length(mean_fit$coefficients) == 0 && length(dispersion_fit$coefficients) == 0) {
    return(structure(list(call = object$call), class = "summary.dglmstarma"))
  }

  coefficients_mean <- fit_coefficient_table(mean_fit, object$target_dim)
  dispersion_family <- dispersion_fit$family
  if (is.null(dispersion_fit$variance_estimation) && object$control$use_fast_if_const_dispersion) {
    dispersion_family$link <- "identity"
    dispersion_family$dispersion <- NULL
    estimates <- dispersion_fit$coefficients
    standard_errors <- sqrt(diag(vcov.dglmstarma(object, return_value = "dispersion")))
    z_values <- (estimates - phi) / standard_errors
    alternative <- match.arg(alternative)
    p_column <- "Pr(>|z|)"
    if (alternative == "two.sided") {
      p_values <- 2 * stats::pnorm(abs(z_values), lower.tail = FALSE)
    } else if (alternative == "less") {
      p_values <- stats::pnorm(z_values, lower.tail = TRUE)
      p_column <- "Pr(< z )"
    } else {
      p_values <- stats::pnorm(z_values, lower.tail = FALSE)
      p_column <- "Pr(> z )"
    }
    labels <- coefficient_labels(dispersion_fit$model, dispersion_fit$coefficients_list,
                                 object$target_dim)
    coefficients_dispersion <- data.frame(Estimate = estimates, `Std. Error` = standard_errors,
                                          `z value` = z_values, `Pr(>|z|)` = p_values,
                                          row.names = labels)
    names(coefficients_dispersion) <- c("Estimate", "Std. Error", "z value", p_column)
  } else {
    coefficients_dispersion <- fit_coefficient_table(dispersion_fit, object$target_dim)
  }

  summary_list <- list(
    call = object$call,
    coefficients_mean = coefficients_mean,
    coefficients_dispersion = coefficients_dispersion,
    distribution = mean_fit$family$distribution,
    link = mean_fit$family$link,
    dispersion_link = dispersion_family$link,
    dispersion_disp_parameter = dispersion_family$dispersion,
    df_mean = nrow(coefficients_mean),
    df_dispersion = nrow(coefficients_dispersion),
    log_likelihood = object$total_log_likelihood,
    aic = object$aic,
    bic = object$bic,
    qic = object$qic
  )
  class(summary_list) <- "summary.dglmstarma"
  return(summary_list)
}
