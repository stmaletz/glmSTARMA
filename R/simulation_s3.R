# -----------------------------------------------------------------------------
# File: simulation_s3.R
# Purpose: Print, plot and summarize GLM and DGLM simulations
# Author: Steffen Maletz
# Last modified: 2026-12-17
# -----------------------------------------------------------------------------

### Print methods

#' @exportS3Method base::print
print.glmstarma_sim <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  d <- dim(x$observations)
  cat("Simulated spatio-temporal GLM\n")
  cat(sprintf("Time-points: %d | Locations: %d\n", d[2], d[1]))
  if (length(x$parameters) > 0) {
    coeffs <- x$parameters
    
    print_coef_block(coeffs, x$model, digits, "True Coefficients")

  } else {
    cat("No coefficients\n")
  }
  invisible(x)
}


#' @exportS3Method base::print
print.dglmstarma_sim <- function(x, digits = max(3, getOption("digits") - 3), ...) {
  d <- dim(x$observations)
  cat("Simulated spatio-temporal DGLM\n")
  cat(sprintf("Time-points: %d | Locations: %d\n", d[2], d[1]))
  if (length(x$parameters_mean) > 0) {
    coeffs <- x$parameters_mean
    print_coef_block(coeffs, x$mean_model, digits, "True Coefficients - Mean Model")
  } else {
    cat("No mean coefficients\n")
  }
  if (length(x$parameters_dispersion) > 0) {
    coeffs <- x$parameters_dispersion
    print_coef_block(coeffs, x$dispersion_model, digits, "True Coefficients - Dispersion Model")
  } else {
    cat("No dispersion coefficients\n")
  }
  invisible(x)
}

# Plots

#' @name plot.glmstarma_sim
#' @title Plot Simulation Objects
#' @description
#' Plot simulated time series returned by \code{\link{glmstarma.sim}} and \code{\link{dglmstarma.sim}}.
#' The methods support optional location filtering and aggregation across locations before plotting.
#'
#' @param x An object of class \code{glmstarma_sim} or \code{dglmstarma_sim}.
#' @param locations Optional numeric vector of row indices selecting the locations to include in the plot.
#' @param aggregate_fun Aggregation function applied across locations for each time point. The default is \code{mean}.
#' @param which_plot For \code{dglmstarma_sim} objects, selects whether to plot the observed values, pseudo-observations, or dispersion values.
#' @param ... Additional arguments passed to \code{aggregate_fun} and the underlying \code{plot()} call.
#'
#' @details
#' For \code{glmstarma_sim} objects, the method plots the aggregated observed series.
#' For \code{dglmstarma_sim} objects, \code{which_plot} controls whether the aggregated observed values,
#' pseudo-observations, or dispersion values are shown.
#'
#' @seealso \code{\link{glmstarma.sim}}, \code{\link{dglmstarma.sim}}
#' @exportS3Method base::plot
plot.glmstarma_sim <- function(x, locations = NULL, aggregate_fun = mean, ...) {
  observations <- get_observations(x)
  if(!is.null(locations)){
    stopifnot("locations must be a numeric vector" = is.numeric(locations),
          "locations must be finite" = all(is.finite(locations)),
          "locations must be row indices" = all(locations > 0 & locations == floor(locations)),
          "locations must not exceed the number of locations in the data" = all(locations <= nrow(observations)))
    observations <- observations[locations, , drop = FALSE]
  }
  aggregated_obs <- apply(observations, 2, aggregate_fun, ...)
  plot(aggregated_obs, type = "l", xlab = "Time", ylab = "Aggregated Observations", ...)
}

#' @rdname plot.glmstarma_sim
#' @exportS3Method base::plot
plot.dglmstarma_sim <- function(x, locations = NULL, which_plot = c("observations", "pseudo", "dispersion"), aggregate_fun = mean, ...) {
  which_plot <- match.arg(which_plot)
  observations <- switch(which_plot,
             observations = get_observations(x),
             pseudo = get_pseudo_observations(x),
             dispersion = get_dispersion_values(x))
  if(!is.null(locations)){
    stopifnot("locations must be a numeric vector" = is.numeric(locations),
          "locations must be finite" = all(is.finite(locations)),
          "locations must be row indices" = all(locations > 0 & locations == floor(locations)),
          "locations must not exceed the number of locations in the data" = all(locations <= nrow(observations)))
    observations <- observations[locations, , drop = FALSE]
  }
  aggregated_obs <- apply(observations, 2, aggregate_fun, ...)
  ylabel <- switch(which_plot,
           observations = "Aggregated Observations",
           pseudo = "Aggregated Pseudo-Observations",
           dispersion = "Aggregated Dispersion Values")
  plot(aggregated_obs, type = "l", xlab = "Time", ylab = ylabel, ...)
}




# Summaries

#' @exportS3Method base::summary
summary.glmstarma_sim <- function(object, ...) {
  obs <- object$observations
  obs_vector <- as.vector(obs)
  d <- dim(obs)
  nloc <- d[1]
  ntime <- d[2]

  family_label <- NA_character_
  if (!is.null(object$family)) {
    if(!is.null(object$family$distribution)) {
      family_label <- as.character(object$family$distribution)
    }
  }
  average_dispersion <- mean(object$family$dispersion)
  link <- object$family$link

  summary_list <- list(
    timepoints = ntime,
    locations = nloc,
    family = family_label,
    link = link,
    mean = mean(obs_vector),
    var = stats::var(obs_vector),
    dispersion = average_dispersion,
    quantiles = stats::quantile(obs_vector, probs = c(0, 0.25, 0.5, 0.75, 1), na.rm = TRUE)
  )

  class(summary_list) <- "summary.glmstarma_sim"
  return(summary_list)
}

#' @exportS3Method base::print
print.summary.glmstarma_sim <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  cat("Summary of simulated spatio-temporal GLM\n")
  cat(sprintf("Time-points: %d | Locations: %d\n", x$timepoints, x$locations))
  cat(sprintf("Family: %s\n", x$family))
  cat(sprintf("Link function: %s\n", x$link))
  cat(sprintf("Average dispersion: %.*f\n", digits, x$dispersion))

  cat(sprintf("Overall mean: %.*f | Var: %.*f\n", digits, x$mean, digits, x$var))
  cat("Quantiles (min, 25%, 50%, 75%, max):\n")
  print(format(x$quantiles, digits = digits))

  invisible(x)
}


#' @exportS3Method base::summary
summary.dglmstarma_sim <- function(object, ...) {
  summarize_vector <- function(values) {
    values <- as.vector(values)
    list(
      mean = mean(values),
      var = stats::var(values),
      quantiles = stats::quantile(values, probs = c(0, 0.25, 0.5, 0.75, 1), na.rm = TRUE)
    )
  }

  family_label <- object$mean_family$distribution

  observations <- object$observations
  d <- dim(observations)
  nloc <- d[1]
  ntime <- d[2]

  summary_list <- list(
    timepoints = ntime,
    locations = nloc,
    mean_family = family_label,
    mean_link = object$mean_family$link,
    dispersion_link =  object$dispersion_family$link,
    observations = summarize_vector(observations),
    pseudo_observations = summarize_vector(object$pseudo_observations),
    dispersion_values = summarize_vector(object$dispersion_values)
  )

  class(summary_list) <- "summary.dglmstarma_sim"
  return(summary_list)
}

#' @exportS3Method base::print
print.summary.dglmstarma_sim <- function(x, digits = max(3L, getOption("digits") - 3L), ...) {
  print_stats_block <- function(title, stats_object) {
    if (is.null(stats_object)) {
      return(invisible(NULL))
    }

    cat(sprintf("\n%s:\n", title))
    cat(sprintf("  Mean: %.*f | Var: %.*f\n", digits, stats_object$mean, digits, stats_object$var))
    cat("  Quantiles (min, 25%, 50%, 75%, max):\n")
    print(format(stats_object$quantiles, digits = digits))
    invisible(NULL)
  }

  cat("Summary of simulated spatio-temporal DGLM\n")
  cat(sprintf("Time-points: %d | Locations: %d\n", x$timepoints, x$locations))
  cat(sprintf("Mean family: %s\n", x$mean_family))
  cat(sprintf("Mean link: %s\n", x$mean_link))
  cat(sprintf("Dispersion link: %s\n", x$dispersion_link))

  print_stats_block("Observed values", x$observations)
  print_stats_block("Pseudo-observations", x$pseudo_observations)
  print_stats_block("Dispersion values", x$dispersion_values)

  invisible(x)
}
