# -----------------------------------------------------------------------------
# File: simulation.R
# Purpose: Validate specifications and simulate GLM and DGLM time series
# Author: Steffen Maletz
# Last modified: 2026-12-17
# -----------------------------------------------------------------------------

#' @rdname glmstarma.sim
#' @title Simulate Spatial Time Series based on GLMs
#' @description Generates a simulated multivariate time series based on a GLM-like model (see \code{\link{glmstarma}} for details)
#'
#' @param ntime Number of time points to simulate after the burn-in period.
#' @param parameters a named list specifying the parameters of the model to be simulated, which has the following elements:
#'   - `intercept` (numeric): Intercept parameter. If an inhomogeneous model is simulated, a value must be specified for each component of the time series.
#'   - `past_obs` (numeric matrix): Parameter values for the past observations. 
#'   - `past_mean` (numeric matrix): Parameter values for the past means.
#'   - `covariates` (numeric matrix): Parameter values for the covariates. 
#' @param model a named list specifying the model for the linear predictor, which can be of the following elements:
#'   - `intercept` is required. Use `"homogeneous"` for a shared intercept or `"inhomogeneous"` for one intercept per location.
#'   - `past_obs` (integer vector/binary matrix): Maximal spatial orders for the time lags in `past_obs_time_lags`. A binary matrix can be passed as an alternative, with the entry in row \eqn{i} and column \eqn{j} indicating whether the \eqn{(i - 1)}-spatial lag for the \eqn{j}-th time lag is included in the model. If not specified, no regression on past observations is performed.
#'   - `past_obs_time_lags` (optional integer vector) indicates the time lags for regression on past observations. Defaults are `seq(length(past_obs))` (for vectors) and `seq(ncol(past_obs))` (for a matrix)
#'   - `past_mean` (integer vector/binary matrix): Spatial orders for the regression on the (latent) feedback process. Values can be entered in the same format as in `past_obs`. If not specified, no regression to the feedback process is performed.
#'   - `past_mean_time_lags` (optional integer vector) indicates the time lags for regression on past values of the feedback process. Defaults are `seq(length(past_mean))` (for vectors) and `seq(ncol(past_mean))` (for a matrix)
#'   - \code{covariates} (integer vector or binary matrix) specifies spatial orders for the covariates supplied in \code{covariates}. Use the same format as for \code{past_obs} or \code{past_mean}, with one entry or column per covariate. The default spatial order is zero.
#' @param wlist List of square spatial weight matrices with one row and one column per location.
#'   Row-normalized matrices are recommended.
#' @param covariates List of numeric covariate matrices or values created with
#'   \code{\link{TimeConstant}} or \code{\link{SpatialConstant}}. A matrix has one row per
#'   location and at least \code{ntime} columns. A time-constant covariate has one value
#'   per location, and a spatially constant covariate has at least \code{ntime} values.
#' @param wlist_past_mean (Optional) List of matrices, which describes spatial dependencies for the past mean. If this is \code{NULL}, the matrices from \code{wlist} are used.
#' @param wlist_covariates (Optional) List of matrices, which describes spatial dependencies for the covariates. If this is \code{NULL}, the matrices from \code{wlist} are used.
#' @param family An object of class \code{stfamily} that specifies the marginal distributions and the type of model fitted.
#' @param n_start Number of observations to be used for the burn-in period
#' @param ... Named simulation options passed to \code{\link{glmstarma_sim.control}}.
#' @param control A list of simulation options passed to \code{\link{glmstarma_sim.control}}.
#'   Each option can be supplied only once across \code{...} and \code{control}.
#' @return A named list of class \code{glmstarma_sim} containing the simulation results.
#'   - `observations` (numeric matrix): The simulated time series
#'   - `link_values` (numeric matrix): The underlying linear predictor resulting from the model and simulation
#'   - `model` (list): The model used for the simulation
#'   - `parameters` (list): The true parameters used for the simulation
#'   - `family` is the \code{stfamily} object with the distribution and link used for the simulation.
#' @examples
#' set.seed(42)
#' n_obs <- 200L
#' W <- generateW("rectangle", 100, 2, 10)
#' model_orders <- list(intercept = "homogeneous", past_obs = 2, past_mean = 1)
#' parameter <- list(intercept = 0.5, past_obs = matrix(c(0.3, 0.2, 0.05), nrow = 3), 
#'                   past_mean = matrix(c(0.1, 0.05), nrow = 2),
#'                   covariates = c(0.75, 0.5))
#' covariates <- list(season = SpatialConstant(sin(2* pi / 12 * seq(n_obs))),
#'                    location = TimeConstant(rnorm(100, sd = 0.81)))
#' # Simulation using marginal poisson distribution
#' glmstarma.sim(n_obs, parameter, model_orders, W, covariates, family = vpoisson("log"))
#' # Simulation using negative binomial marginals
#' glmstarma.sim(n_obs, parameter, model_orders, W, covariates, 
#'               family = vnegative.binomial(dispersion = 3))
#' @export
glmstarma.sim <- function(ntime, parameters, model, family = NULL, wlist, covariates = list(),
                          wlist_past_mean = NULL, wlist_covariates = NULL, n_start = 100L,
                          ..., control = list(...)){
  check_simulation_length(ntime, n_start)
  stopifnot("family must be specified" = !is.null(family),
            "family must be of class stfamily" = inherits(family, "stfamily"),
            "covariates must be submitted in a list" = is.list(covariates),
            "parameters must be submitted in a list" = is.list(parameters))

    dim <- wlist_check(wlist, wlist_past_mean = wlist_past_mean,
                       wlist_covariates = wlist_covariates)
    check_family_size(family, dim)
    check_dispersion_dimensions(family$dispersion, dim, 1L)

    # Align coefficients and covariates with the normalized model orders
    temp <- model_and_parameter_check(model, parameters, dim, covariates, "parameters")
    model <- temp$model
    parameters <- temp$parameters
    covariates <- temp$covariates
    # Check that the burn-in covers the required link history
    max_lag <- max(c(0L, model$past_obs_time_lags, model$past_mean_time_lags))
    stopifnot("n_start must be larger than the maximum time lag in the model" = n_start >= max_lag)

    if(ifelse(is.null(parameters$past_obs), 0, sum(abs(parameters$past_obs))) + ifelse(is.null(parameters$past_mean), 0, sum(abs(parameters$past_mean))) >= 1){
        warning("Parameters of the model may not ensure stability of the process. Use with caution.")
    }
    if(family$non_negative_parameters && any(unlist(parameters) < 0)){
        stop("All parameters in the mean model must be non-negative for the selected mean family.")
    }

    wlist_length <- length(wlist)
    check_length_of_wlist(nrow(model$past_obs), wlist_length, 0, "wlist")
    check_length_of_wlist(nrow(model$past_mean), length(wlist_past_mean), wlist_length, "wlist_past_mean")
    if(length(covariates) > 0){
        covariate_check(covariates, ntime, dim, family)
        check_length_of_wlist(nrow(model$covariates), length(wlist_covariates), wlist_length, "wlist_covariates")
    }

    control <- resolve_control(glmstarma_sim.control, control, if (!missing(control)) list(...))
    check_initial_link_dimensions(control$init_link, dim, max_lag)
    control$parameter_init <- parameters

    if(!is.null(family$copula)){
        if(family$copula %in% c("normal", "t")){
            copula_obj <- copula::ellipCopula(family$copula, param = family$copula_param, dim = nrow(wlist[[1]]))
        } else {
            copula_obj <- copula::archmCopula(family$copula, param = family$copula_param, dim = nrow(wlist[[1]]))
        }
    } else {
        copula_obj <- NULL
    }
    # Run the native recursion using the validated specification
    result <- glmstarma_sim_cpp(ntime, parameters, model, wlist, wlist_past_mean, family, covariates, wlist_covariates, copula_obj, n_start, control)
    class(result) <- "glmstarma_sim"
    result$family <- family
    return(result)
}


#' @rdname dglmstarma.sim
#' @title Simulate Spatial Time Series based on DGLMs
#' @description Generates a simulated multivariate time series based on a GLM-like model (see \code{\link{dglmstarma}} for details)
#'
#' @param ntime Number of time points to simulate after the burn-in period.
#' @param parameters_mean a named list specifying the parameters of the model to be simulated:
#'   - `intercept` (numeric): Intercept parameter. If an inhomogeneous model is simulated, a value must be specified for each component of the time series.
#'   - `past_obs` (numeric matrix): Parameter values for the past observations. 
#'   - `past_mean` (numeric matrix): Parameter values for the past means.
#'   - `covariates` (numeric matrix): Parameter values for the covariates.
#' @param parameters_dispersion a named list specifying the parameters of the dispersion model to be simulated, with the same possible elements as in \code{parameters_mean}.
#' @param model_mean a named list specifying the model for the linear predictor, which can be of the following elements:
#'   - `intercept` is required. Use `"homogeneous"` for a shared intercept or `"inhomogeneous"` for one intercept per location.
#'   - `past_obs` (integer vector/binary matrix): Maximal spatial orders for the time lags in `past_obs_time_lags`. A binary matrix can be passed as an alternative, with the entry in row \eqn{i} and column \eqn{j} indicating whether the \eqn{(i - 1)}-spatial lag for the \eqn{j}-th time lag is included in the model. If not specified, no regression on past observations is performed.
#'   - `past_obs_time_lags` (optional integer vector) indicates the time lags for regression on past observations. Defaults are `seq(length(past_obs))` (for vectors) and `seq(ncol(past_obs))` (for a matrix)
#'   - `past_mean` (integer vector/binary matrix): Spatial orders for the regression on the (latent) feedback process. Values can be entered in the same format as in `past_obs`. If not specified, no regression to the feedback process is performed.
#'   - `past_mean_time_lags` (optional integer vector) indicates the time lags for regression on past values of the feedback process. Defaults are `seq(length(past_mean))` (for vectors) and `seq(ncol(past_mean))` (for a matrix)
#'   - \code{covariates} (integer vector or binary matrix) specifies spatial orders for the covariates supplied in \code{covariates_mean}. Each entry or column corresponds to one covariate. The default spatial order is zero.
#' @param model_dispersion a named list specifying the model for the dispersion linear predictor, with the same possible elements as in \code{model_mean}. Orders supplied in \code{past_obs} are applied to the pseudo-observations.
#' @param family An object of class \code{stfamily} that specifies the marginal distributions of the observations and the link-function for the mean model.
#' @param dispersion_link Link function for the dispersion model. Possible values are \code{"log"} (default), \code{"identity"}, and \code{"inverse"}.
#' @param wlist List of square spatial weight matrices with one row and one column per location.
#'   Row-normalized matrices are recommended.
#' @param covariates_mean List of covariates for the mean model. A matrix has one row
#'   per location and at least \code{ntime} columns. See \code{covariates} in
#'   \code{\link{glmstarma.sim}} for the supported covariate formats.
#' @param covariates_dispersion List of covariates for the dispersion model, with the same
#'   formats and dimensions as \code{covariates_mean}.
#' @param pseudo_observations Method to generate the  pseudo-observations for the dispersion model. Possible values are \code{"deviance"} (default) and \code{"pearson"}.
#' @param wlist_past_mean (Optional) List of matrices, which describes spatial dependencies for the past mean. If this is \code{NULL}, the matrices from \code{wlist} are used. 
#' @param wlist_covariates (Optional) List of matrices, which describes spatial dependencies for the covariates. If this is \code{NULL}, the matrices from \code{wlist} are used.
#' @param wlist_pseudo_obs (Optional) List of matrices, which describes spatial dependencies for the pseudo-observations in the dispersion model. If this is \code{NULL}, the matrices from \code{wlist} are used.
#' @param wlist_past_dispersion (Optional) List of matrices, which describes spatial dependencies for the past dispersion in the dispersion model. If this is \code{NULL}, the matrices from \code{wlist} are used.
#' @param wlist_covariates_dispersion (Optional) List of matrices, which describes spatial dependencies for the covariates in the dispersion model. If this is \code{NULL}, the matrices from \code{wlist} are used.
#' @param n_start Number of observations to be used for the burn-in period
#' @param ... Named simulation options passed to \code{\link{glmstarma_sim.control}}.
#' @param control A list of simulation options passed to \code{\link{glmstarma_sim.control}}.
#'   Each option can be supplied only once across \code{...} and \code{control}.
#' @return A named list of class \code{dglmstarma_sim} containing the simulation results.
#'   - `observations` (numeric matrix): The simulated time series
#'   - `link_values` (numeric matrix): The underlying linear predictor resulting from the model and simulation
#'   - `pseudo_observations` (numeric matrix): The pseudo-observations generated for the dispersion model
#'   - `dispersion_values` (numeric matrix): The dispersion values resulting from the dispersion model
#'   - `mean_model` (list): The mean model used for the simulation
#'   - `dispersion_model` (list): The dispersion model used for the simulation
#'   - `parameters_mean` (list): The true parameters used for the mean model
#'   - `parameters_dispersion` (list): The true parameters used for the dispersion model
#'   - `mean_family` is the \code{stfamily} object with the distribution and link used for the mean model.
#'   - `dispersion_family` is the Gamma family with the link used for the dispersion model.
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
#' dglmstarma.sim(n_obs, params_mean, params_dispersion, model_orders_mean, 
#'               model_orders_dispersion, family = family,
#'               wlist = W, pseudo_observations = "deviance", 
#'               covariates_mean = covariates_mean,
#'               covariates_dispersion = covariates_dispersion)
#' @export
dglmstarma.sim <- function(ntime, parameters_mean, parameters_dispersion, model_mean, model_dispersion, 
                           family = NULL, dispersion_link = c("log", "identity", "inverse"),
                           wlist = NULL, covariates_mean = list(), covariates_dispersion = list(), pseudo_observations = c("deviance", "pearson"),
                           wlist_past_mean = NULL, wlist_covariates = NULL, wlist_pseudo_obs = NULL, 
                           wlist_past_dispersion = NULL, wlist_covariates_dispersion = NULL, n_start = 100L,
                           ..., control = list(...)){
  check_simulation_length(ntime, n_start)
  control <- resolve_control(glmstarma_sim.control, control, if (!missing(control)) list(...))
  
  
  stopifnot("family must be specified" = !is.null(family),
            "family must be of class stfamily" = inherits(family, "stfamily"),
            "The vpoisson family is not supported for dglmstarma models. Please use vquasipoisson instead." = family$distribution != "poisson",
            "The vbinomial family is not supported for dglmstarma models. Please use vquasibinomial instead." = family$distribution != "binomial",
            "covariates_mean must be submitted in a list" = is.list(covariates_mean),
            "covariates_dispersion must be submitted in a list" = is.list(covariates_dispersion),
            "parameters must be submitted in a list" = is.list(parameters_mean) & is.list(parameters_dispersion))

    dim <- wlist_check(wlist, wlist_past_mean = wlist_past_mean,
                       wlist_covariates = wlist_covariates, wlist_pseudo_obs = wlist_pseudo_obs,
                       wlist_past_dispersion = wlist_past_dispersion,
                       wlist_covariates_dispersion = wlist_covariates_dispersion)
    check_family_size(family, dim)
    check_dispersion_dimensions(family$dispersion, dim)

    dispersion_link <- match.arg(dispersion_link)
    dispersion_family <- vgamma(dispersion_link, dispersion = 2, const = control$dispersion_constant)

    pseudo_observations <- match.arg(pseudo_observations)
    if(family$distribution == "negative_binomial" && pseudo_observations == "deviance"){
        pseudo_observations <- "pearson"
    }

    # Normalize coefficients and orders for both component models
    temp <- model_and_parameter_check(model_mean, parameters_mean, dim, covariates_mean,
                                      "parameters_mean")
    model_mean <- temp$model
    parameters_mean <- temp$parameters
    covariates_mean <- temp$covariates
    if(ifelse(is.null(parameters_mean$past_obs), 0, sum(abs(parameters_mean$past_obs))) + ifelse(is.null(parameters_mean$past_mean), 0, sum(abs(parameters_mean$past_mean))) >= 1){
        warning("Parameters of the mean model may not ensure stability of the process. Use with caution.")
    }
    if(family$non_negative_parameters && any(unlist(parameters_mean) < 0)){
        stop("All parameters in the mean model must be non-negative for the selected mean family.")
    }
    temp <- model_and_parameter_check(model_dispersion, parameters_dispersion, dim,
                                      covariates_dispersion, "parameters_dispersion")
    model_dispersion <- temp$model
    parameters_dispersion <- temp$parameters
    covariates_dispersion <- temp$covariates
    # Use enough starting columns for the longer of the two lag histories
    max_lag <- max(c(0L, model_mean$past_obs_time_lags, model_mean$past_mean_time_lags,
                     model_dispersion$past_obs_time_lags, model_dispersion$past_mean_time_lags))
    stopifnot("n_start must be at least the maximum time lag in both models" = n_start >= max_lag)
    check_initial_link_dimensions(control$init_link, dim, max_lag)
    if(ifelse(is.null(parameters_dispersion$past_obs), 0, sum(abs(parameters_dispersion$past_obs))) + ifelse(is.null(parameters_dispersion$past_mean), 0, sum(abs(parameters_dispersion$past_mean))) >= 1){
        warning("Parameters of the dispersion model may not ensure stability of the process. Use with caution.")
    }
    if(dispersion_family$non_negative_parameters && any(unlist(parameters_dispersion) < 0)){
        stop("All parameters in the dispersion model must be non-negative for the selected dispersion link.")
    }

    # Match the spatial weights and covariates to the active terms
    wlist_length <- length(wlist)
    check_length_of_wlist(nrow(model_mean$past_obs), wlist_length, 0, "wlist")
    check_length_of_wlist(nrow(model_mean$past_mean), length(wlist_past_mean), wlist_length, "wlist_past_mean")
    if(length(covariates_mean) > 0){
        covariate_check(covariates_mean, ntime, dim, family)
        check_length_of_wlist(nrow(model_mean$covariates), length(wlist_covariates), wlist_length, "wlist_covariates")
    }
    check_length_of_wlist(nrow(model_dispersion$past_obs), length(wlist_pseudo_obs), wlist_length, "wlist_pseudo_obs")
    check_length_of_wlist(nrow(model_dispersion$past_mean), length(wlist_past_dispersion), wlist_length, "wlist_past_dispersion")
    if(length(covariates_dispersion) > 0){
        covariate_check(covariates_dispersion, ntime, dim, dispersion_family)
        check_length_of_wlist(nrow(model_dispersion$covariates), length(wlist_covariates_dispersion), wlist_length, "wlist_covariates_dispersion")
    }
    
    control$parameter_init <- parameters_mean

    if(!is.null(family$copula)){
        if(family$copula %in% c("normal", "t")){
            copula_obj <- copula::ellipCopula(family$copula, param = family$copula_param, dim = nrow(wlist[[1]]))
        } else {
            copula_obj <- copula::archmCopula(family$copula, param = family$copula_param, dim = nrow(wlist[[1]]))
        }
    } else {
        copula_obj <- NULL
    }

    # Run the joint native recursion
    result <- dglmstarma_sim_cpp(ntime, parameters_mean, parameters_dispersion,
                                 family, dispersion_family,
                                 model_mean, model_dispersion, pseudo_observations, wlist, 
                                 covariates_mean, covariates_dispersion, wlist_past_mean, wlist_covariates,
                                 wlist_pseudo_obs, wlist_past_dispersion, wlist_covariates_dispersion,
                                 control, copula_obj, n_start)
    result$mean_family <- family
    result$dispersion_family <- dispersion_family
    class(result) <- "dglmstarma_sim"
    return(result)
}

