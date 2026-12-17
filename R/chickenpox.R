# -----------------------------------------------------------------------------
# File: chickenpox.R
# Purpose: Document the Hungarian chickenpox example data
# Author: Steffen Maletz
# Last modified: 2026-12-17
# -----------------------------------------------------------------------------

#' @title Chickenpox Infections in Hungary
#'
#' @description Multivariate count time series consisting of weekly chickenpox infections in the districts of Hungary.
#'
#' @format
#' \describe{
#'   \item{chickenpox}{
#'     A matrix with counts of chickenpox infections (rows = districts, columns = time points).
#'   }
#'   \item{W_hungary}{
#'     A list of matrices containing spatial weight matrices:
#'     \enumerate{
#'      \item Identity matrix.  
#'      \item Row-normalized adjacency matrix of the districts.
#'   }}
#'  \item{population_hungary}{
#'    A numeric matrix containing the population per 10000 inhabitants of each district over time.}
#' }
#' @details
#' This dataset contains chickenpox counts in the 20 districts (NUTS 3) of Hungary over a time period of 522 weeks (from 2005 to 2014).
#'
#' The row-normalized adjacency matrix indicates which districts share a common border.
#'
#' The population data is only availabyle on a yearly basis and has been linearly interpolated by us to obtain weekly estimates.
#'
#' The dataset is not included directly in the package.
#' Use \code{load_data("chickenpox")} to download it.
#' @source
#' The data originate from the UCI Machine Learning Repository and the 
#' Hungarian Central Statistical Office and are licensed under the 
#' Creative Commons Attribution 4.0 International (CC BY 4.0) license:
#'   * \url{https://archive.ics.uci.edu/dataset/580/hungarian+chickenpox+cases}
#'   * \url{https://www.ksh.hu/stadat_files/nep/en/nep0034.html}
#'
#' @examples
#' \donttest{
#' dat <- load_data("chickenpox", directory = tempdir())
#' chickenpox <- dat$chickenpox
#' population_hungary <- dat$population_hungary
#' W_hungary <- dat$W_hungary
#'
#' covariates <- list(population = population_hungary, 
#'                  season_cos = SpatialConstant(cos(2 * pi / 52 * 1:522)),
#'                  season_sin = SpatialConstant(sin(2 * pi / 52 * 1:522)))
#' glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
#'           covariates = covariates, family = vpoisson("log"))
#' glmstarma(chickenpox, list(past_obs = 1), wlist = W_hungary, 
#'           covariates = covariates, family = vnegative.binomial("log"))
#'
#' mean_model <- list(past_obs = rep(1, 7))
#' dispersion_model <- list(past_obs = 1)
#' dglmstarma(chickenpox, mean_model, dispersion_model, family = vquasipoisson("log"),
#'            dispersion_link = "log", wlist = W_hungary, covariates_mean = covariates)
#' }
#' @docType data
#' @name chickenpox
#' @keywords datasets
NULL


