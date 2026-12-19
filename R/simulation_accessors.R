# -----------------------------------------------------------------------------
# File: simulation_accessors.R
# Purpose: Extract model specifications and generated series from simulations
# Author: Steffen Maletz
# Last modified: 2026-12-17
# -----------------------------------------------------------------------------

#' @title Accessors for Spatio-Temporal GLM and DGLM Simulation Objects
#' @name accessors_simulation
#' @description
#' These functions provide access to various components of the simulation objects returned by \code{\link{glmstarma.sim}} and \code{\link{dglmstarma.sim}}.
#'
#' @param object Object of class \code{"glmstarma_sim"} or \code{"dglmstarma_sim"}.
#' @param ... Additional arguments passed to the selected method.
#' @param type For \code{get_parameters}, \code{get_model_orders}, and \code{get_family}
#'   on a DGLM simulation, select the \code{"mean"} (default) or \code{"dispersion"} model.
#'
#' @return The return value depends on the specific accessor function called:
#' - \code{get_observations}: Returns the simulated observations as a numeric matrix.
#' - \code{get_link_values}: Returns the linear predictor values as a numeric matrix.
#' - \code{get_parameters}: Returns the model parameters as a list.
#' - \code{get_model_orders}: Returns the model orders as a list.
#' - \code{get_pseudo_observations}: Returns the pseudo-observations for the dispersion model as a numeric matrix (only for \code{"dglmstarma_sim"} objects).
#' - \code{get_dispersion_values}: Returns the dispersion values as a numeric matrix.
#' - \code{get_family}: Returns the \code{stfamily} object used in the simulation.
#'
#' @examples
#' set.seed(42)
#' n_obs <- 200L
#' W <- generateW("rectangle", 100, 2, 10)
#' model_orders_mean <- list(intercept = "homogeneous",
#'                           past_obs = 2, past_mean = 1,
#'                           covariates = c(0, 0))
#' model_orders_dispersion <- list(intercept = "homogeneous",
#'                                 past_obs = 1,
#'                                 covariates = c(0, 0))
#'
#' covariates_mean <- list(season = SpatialConstant(sin(2 * pi / 12 * seq(n_obs))),
#'                   location = TimeConstant(rnorm(100, sd = 0.81)))
#'
#' covariates_dispersion <- list(season = SpatialConstant(sin(2 * pi / 24 * seq(n_obs))),
#'                         location = TimeConstant(runif(100)))
#'
#' params_mean <- list(intercept = 0.6,
#'                     past_mean = matrix(c(0.2, 0.1), nrow = 2),
#'                     past_obs = matrix(c(0.2, 0.1, 0.05), nrow = 3),
#'                     covariates = matrix(c(0.9, 0.2), ncol = 2))
#' params_dispersion <- list(intercept = 0.5,
#'                     past_obs = matrix(c(0.5, 0.2), nrow = 2),
#'                     covariates = matrix(c(0.1, 0.75), ncol = 2))
#' family <- vnormal(copula = "frank", copula_param = 2)
#' sim <- dglmstarma.sim(n_obs, params_mean, params_dispersion, model_orders_mean,
#'               model_orders_dispersion, family = family,
#'               wlist = W, pseudo_observations = "deviance",
#'               covariates_mean = covariates_mean,
#'               covariates_dispersion = covariates_dispersion)
#'
#'
#' get_observations(sim)
#' get_link_values(sim)
#' get_parameters(sim)
#' get_parameters(sim, type = "dispersion")
#' get_model_orders(sim)
#' get_pseudo_observations(sim)
#' get_dispersion_values(sim)
#' get_family(sim)
#'
#' @seealso [glmstarma.sim], [dglmstarma.sim]
#'
#' @export
get_observations <- function(object, ...) UseMethod("get_observations")

#' @exportS3Method
get_observations.glmstarma_sim <- function(object, ...) {
  object$observations
}

#' @exportS3Method
get_observations.dglmstarma_sim <- function(object, ...) {
  object$observations
}

#' @rdname accessors_simulation
#' @export
get_link_values <- function(object, ...) UseMethod("get_link_values")

#' @exportS3Method
get_link_values.glmstarma_sim <- function(object, ...) {
  object$link_values
}

#' @exportS3Method
get_link_values.dglmstarma_sim <- function(object, ...) {
  object$link_values
}



#' @rdname accessors_simulation
#' @export
get_parameters <- function(object, ...) UseMethod("get_parameters")

#' @exportS3Method
get_parameters.glmstarma_sim <- function(object, ...) {
  object$parameters
}

#' @exportS3Method
#' @rdname accessors_simulation
get_parameters.dglmstarma_sim <- function(object, type = c("mean", "dispersion"), ...) {
    type <- match.arg(type)
    if (type == "mean") return(object$parameters_mean)
    if (type == "dispersion") return(object$parameters_dispersion)
}



#' @rdname accessors_simulation
#' @export
get_model_orders <- function(object, ...) UseMethod("get_model_orders")

#' @exportS3Method
get_model_orders.glmstarma_sim <- function(object, ...) {
  object$model
}

#' @exportS3Method
#' @rdname accessors_simulation
get_model_orders.dglmstarma_sim <- function(object, type = c("mean", "dispersion"), ...) {
    type <- match.arg(type)
    if (type == "mean") return(object$mean_model)
    if (type == "dispersion") return(object$dispersion_model)
}

#' @rdname accessors_simulation
#' @export
get_pseudo_observations <- function(object, ...) UseMethod("get_pseudo_observations")

#' @exportS3Method
get_pseudo_observations.dglmstarma_sim <- function(object, ...) {
  object$pseudo_observations
}


#' @rdname accessors_simulation
#' @export
get_dispersion_values <- function(object, ...) UseMethod("get_dispersion_values")

#' @exportS3Method
get_dispersion_values.glmstarma_sim <- function(object, ...) {
  if(length(object$family$dispersion) == 1){
    return(matrix(object$family$dispersion, nrow = nrow(object$observations), ncol = ncol(object$observations)))
  }
  if(length(object$family$dispersion) == nrow(object$observations)){
    return(matrix(object$family$dispersion, nrow = nrow(object$observations), ncol = ncol(object$observations)))
  }
  return(object$family$dispersion)
}

#' @exportS3Method
get_dispersion_values.dglmstarma_sim <- function(object, ...) {
  object$dispersion_values
}

#' @rdname accessors_simulation
#' @export
get_family <- function(object, ...) UseMethod("get_family")

#' @exportS3Method
get_family.glmstarma_sim <- function(object, ...) {
  object$family
}

#' @exportS3Method
#' @rdname accessors_simulation
get_family.dglmstarma_sim <- function(object, type = c("mean", "dispersion"), ...) {
  type <- match.arg(type)
  if (type == "mean") return(object$mean_family)
  if (type == "dispersion") return(object$dispersion_family)
}
