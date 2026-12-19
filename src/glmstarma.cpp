/*
-----------------------------------------------------------------------------
    File: glmstarma.cpp
    Purpose: Fit a GLM and estimate its shared dispersion when requested
    Author: Steffen Maletz
    Last modified: 2026-12-17
-----------------------------------------------------------------------------
*/

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp17)]]
#include "glmstarma.h"
#include <cmath>

// Purpose
//   Fit one spatio-temporal mean model and estimate shared dispersion when requested.
//
// Called by
//   - The public glmstarma() wrapper after R-side input and control validation.
//
// Inputs and requirements
//   - ts has one row per location and one column per time point.
//   - model and covariate_list contain normalized lag and covariate terms.
//   - wlist_ar is the base weight list. Optional weight lists specialize feedback and covariate
//     effects.
//
// Result and effects
//   - Returns accepted coefficients, fitted values, fit diagnostics and optimizer status.
//   - The R wrapper stores the call and input weights for use by downstream S3 methods.
// [[Rcpp::export]]
Rcpp::List glmstarma_cpp(const arma::mat &ts, const Rcpp::List &covariate_list, 
    const Rcpp::List &model, const Rcpp::List &wlist_ar, 
    const Rcpp::Nullable<Rcpp::List> wlist_ma, const Rcpp::Nullable<Rcpp::List> wlist_covariates, 
    const Rcpp::List &family, const Rcpp::List &control)
{
    // Control and family settings
    const bool use_sparsity = Rcpp::as<bool>(control["use_sparsity"]);
    const double sparsity_threshold = Rcpp::as<double>(control["sparsity_threshold"]);
    const std::string dispersion_estimation_type = Rcpp::as<std::string>(control["dispersion_est_type"]);
    const bool estimate_dispersion = Rcpp::as<bool>(family["estimate_dispersion"]);

    Rcpp::RObject init_method_param = control["parameter_init"];
    Rcpp::RObject init_method_link = control["init_link"];

    // Effective fit window
    const unsigned int dim = ts.n_rows;

    Orders orders(model, ts.n_rows, ts.n_cols);
    const auto observations = Model::check_fit_observations(dim, orders.n_obs_effective,
                                                           orders.n_param, "The GLM");
    const double dispersion_df = estimate_dispersion ?
        Model::check_residual_degrees_of_freedom(observations, orders.n_param, "The GLM") : 0.0;
    CovariateList covariates(covariate_list, ts.n_cols, ts.n_rows, 0, 0);
    std::unique_ptr<Family> fam(Family::create(family));

    // Starting coefficients and history
    arma::vec start_param = Model::init_param(init_method_param, orders, ts, fam.get());

    arma::vec intercept(orders.n_param_intercept);
    arma::mat ar_params(orders.autoregressive_orders.n_rows, orders.autoregressive_orders.n_cols);
    arma::mat ma_params(orders.moving_average_orders.n_rows, orders.moving_average_orders.n_cols);
    arma::mat cov_params(orders.covariate_orders.n_rows, orders.covariate_orders.n_cols);
    Parameter::create_param_matrices(start_param, orders, intercept, ar_params, ma_params, cov_params);

    arma::mat link_init;
    if (orders.n_param_ma > 0 && Rf_isString(init_method_link) &&
        Rcpp::as<std::string>(init_method_link) == "parameter") {
        const double denominator = 1.0 - (arma::accu(ar_params) + arma::accu(ma_params));
        if (denominator == 0.0 || !std::isfinite(denominator)) {
            Rcpp::stop("'init_link = \"parameter\"' requires finite initial link values.");
        }
        const double initial_link = arma::mean(intercept) / denominator;
        if (!std::isfinite(initial_link)) {
            Rcpp::stop("'init_link = \"parameter\"' requires finite initial link values.");
        }
        link_init.set_size(dim, orders.max_time_lag);
        link_init.fill(initial_link);
    } else {
        link_init = Model::init_link(init_method_link, orders, ts, fam.get());
    }

    // Spatial weights and working design
    std::unique_ptr<Neighborhood> W_ar(Neighborhood::create(wlist_ar, sparsity_threshold, use_sparsity));
    std::unique_ptr<Neighborhood> W_ma(Neighborhood::create_neighbor(orders.n_param_ma, wlist_ma, W_ar.get(), dim, sparsity_threshold, use_sparsity));
    std::unique_ptr<Neighborhood> W_covariates(Neighborhood::create_neighbor(orders.n_param_cov, wlist_covariates, W_ar.get(), dim, sparsity_threshold, use_sparsity));

    Design model_design(ts, &covariates, link_init, &orders, fam.get(), W_ar.get(), W_ma.get(), W_covariates.get());
    std::unique_ptr<FittingObject> fitting(FittingObject::create(ts, &model_design, &orders, &covariates, W_ma.get(), fam.get(), control));

    // Optimize coefficients
    arma::vec estimation = fitting->fit(start_param);
    Rcpp::List fitting_info = fitting->get_fitting_info();
    Rcpp::List algorithm_info = fitting->get_algorithm_info();
    fitting.reset();

    // Estimate dispersion from the final residuals when requested
    arma::vec fitted = model_design.update_design(estimation, &orders, fam.get(), W_ma.get());
    double dispersion_est = 1.0;
    arma::vec ts_vec = arma::vectorise(ts.tail_cols(orders.n_obs_effective));
    if(estimate_dispersion)
    {
        fitted = fam->inverse_link(fitted);
        arma::vec residuals = dispersion_estimation_type == "deviance" ? fam->deviance_residual(ts_vec, fitted) : fam->pearson_residual(ts_vec, fitted);
        if(fam->family_in_R == "negative_binomial"){
            residuals -= 1;
            residuals /= fitted;
        }
        residuals /= dispersion_df;
        dispersion_est = arma::accu(residuals);
        if(fam->family_in_R == "negative_binomial" && dispersion_est < 0.0){
            dispersion_est = 0.0;
        }
        fam->dispersion = dispersion_est;
        fam->const_dispersion = true;
    }

    // Report coefficient blocks and fit diagnostics
    Parameter param(estimation, orders);
    Rcpp::List param_est = param.return_param_list();

    Rcpp::List results;
    results["covariates"] = covariate_list;
    results["model"] = model;
    results["family"] = family;
    if(estimate_dispersion)
    {
        results["dispersion"] = dispersion_est;
    }
    results["control"] = control;
    results["coefficients_list"] = param_est;
    results["coefficients"] = estimation;
    results["target_dim"] = dim;
    results["n_obs_effective"] = orders.n_obs_effective;
    results["max_time_lag"] = orders.max_time_lag;
    Model::append_fit_diagnostics(results, estimation, ts_vec, model_design, orders,
                                  W_ma.get(), *fam, observations, ts.n_cols, "GLM");
    results["fitted.values"] = fam->inverse_link(model_design.link_vals);
    results["link_values"] = model_design.link_vals;
    results["algorithm"] = algorithm_info;
    results["convergence"] = fitting_info;


    return results;
}

