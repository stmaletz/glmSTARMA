/*
-----------------------------------------------------------------------------
    File: simulation.cpp
    Purpose: Simulate GLM and DGLM observations through their native recursions
    Author: Steffen Maletz
    Last modified: 2026-12-17
-----------------------------------------------------------------------------
*/

#include "glmstarma.h"

// Purpose
//   Prepare the starting link columns for a simulation.
//
// Called by
//   - glmstarma_sim_cpp() for GLM lag history.
//   - dglmstarma_sim_cpp() using the greater lag history required by its two components.
//
// Inputs and requirements
//   - method is a supplied matrix or the parameter-based initialization rule.
//   - parameters holds the mean intercept and lag coefficients for the shared starting value.
//
// Result and effects
//   - A matrix with dim rows and max_lag columns.
static arma::mat simulation_initial_links(const Rcpp::RObject &method, const Parameter &parameters,
                                          unsigned int dim, unsigned int max_lag)
{
    if (Rf_isMatrix(method)) {
        arma::mat initial = Rcpp::as<arma::mat>(method);
        if (initial.n_rows != dim || initial.n_cols != max_lag) {
            Rcpp::stop("'init_link' must match the number of locations and the maximum time lag.");
        }
        return initial;
    }

    const double denominator = 1.0 - (arma::accu(parameters.ma_params) + arma::accu(parameters.ar_params));
    const double initial = arma::mean(parameters.intercept) / denominator;
    return arma::mat(dim, max_lag, arma::fill::value(initial));
}

// Purpose
//   Draw the initial history and advance the GLM recursion one time point at a time.
//
// Called by
//   - glmstarma_sim_cpp() after allocating output buffers and weighting neighborhoods.
//
// Inputs and requirements
//   - observations and link_values are allocated for burn-in plus retained columns.
//   - initial_link provides all lagged columns. burn_in covers at least those columns.
//   - The spatial weight objects already contain the coefficients for each active term.
//
// Result and effects
//   - Fills observations and link_values in place.
//   - Covariates enter the recursion when the burn-in ends.
void glmstarma_sim_internal(arma::mat &observations, arma::mat &link_values, const arma::mat &initial_link, const Family * fam, 
                            const arma::vec &intercept, const Orders &model_order, Neighborhood* wlist_ar, Neighborhood* wlist_ma, 
                            const CovariateList &covariates, Neighborhood* wlist_cov, const unsigned int &burn_in)
{
    const unsigned int dim = observations.n_rows;
    arma::vec sample(dim);
    arma::vec temp_link(dim);
    arma::vec temp(dim);
    arma::vec temp_expectation(dim);
    arma::vec inter = (intercept.n_elem == 1) ? arma::vec(dim, arma::fill::value(intercept(0))) : intercept;
    arma::mat initial_mean = fam->inverse_link( initial_link );
    // Seed response and link histories from the initial lag columns
    for(unsigned int t = 0; t < initial_link.n_cols; t++)
    {
        check_interrupt_periodically(t);
        sample = fam->sample(initial_mean.col(t));
        observations.col(t) = sample;
        link_values.col(t) = initial_link.col(t);
    }
    // Covariate effects enter the recursion after burn-in.
    for (unsigned int t = initial_link.n_cols; t < observations.n_cols; ++t)
    {
        const bool in_burn_in = t < burn_in;
        check_interrupt_periodically(t - (in_burn_in ? initial_link.n_cols : burn_in));
        Model::calculate_link_value_at(t, link_values, observations, model_order, fam, inter,
                                       &covariates, wlist_ar, wlist_ma, wlist_cov, in_burn_in);
        temp_link = link_values.col(t);
        temp_expectation = fam->inverse_link(temp_link);
        sample = fam->sample(temp_expectation);
        observations.col(t) = sample;
    }
}

// Purpose
//   Allocate and populate a native GLM simulation.
//
// Called by
//   - The public glmstarma.sim() wrapper after model, coefficient and covariate validation.
//
// Inputs and requirements
//   - n_obs_in_time and n_start define the retained and burn-in lengths.
//   - The normalized model, coefficients, spatial weights and family determine the recurrence and
//     draws.
//   - A supplied copula adds dependence across locations in each draw.
//
// Result and effects
//   - Returns observations, links and the corresponding model and coefficient specification.
//   - The returned time axis follows the return_burn_in control.
// [[Rcpp::export]]
Rcpp::List glmstarma_sim_cpp(const Rcpp::IntegerVector& n_obs_in_time, const Rcpp::List& parameters, const Rcpp::List& model, const Rcpp::List& wlist_ar, 
                             const Rcpp::Nullable<Rcpp::List> wlist_ma, const Rcpp::List& family, const Rcpp::List& covariates, const Rcpp::Nullable<Rcpp::List> wlist_covariates,
                             const Rcpp::Nullable<Rcpp::S4> copula_obj, const Rcpp::IntegerVector& n_start, const Rcpp::List &control)
{
    // Simulation controls and total time axis
    const bool use_sparsity = Rcpp::as<bool>(control["use_sparsity"]);
    const bool return_burn_in = Rcpp::as<bool>(control["return_burn_in"]);
    const double sparsity_threshold = Rcpp::as<double>(control["sparsity_threshold"]);
    if(n_obs_in_time.size() != 1 || n_obs_in_time[0] <= 0 ||
       n_start.size() != 1 || n_start[0] <= 0) {
        Rcpp::stop("ntime and n_start must each be a positive integer.");
    }
    const int number_of_observations_in_time = n_obs_in_time[0];
    const int burn_in = n_start[0];

    const unsigned int dim = Neighborhood::get_matrix_dim(wlist_ar[0]);
    const unsigned int n_total = checked_dimension_sum(number_of_observations_in_time, burn_in, "ntime + n_start");
    checked_matrix_elements(dim, n_total, "Simulation matrix");
    Orders model_order(model, dim, number_of_observations_in_time);
    Parameter param(parameters, model_order);
    const arma::mat initial_links = simulation_initial_links(control["init_link"], param, dim,
                                                            model_order.max_time_lag);

    std::unique_ptr<Family> fam(Family::create(family, copula_obj));
    arma::mat ts(dim, n_total);
    arma::mat link_values(dim, n_total);
    CovariateList covariate_list(covariates, number_of_observations_in_time, dim, burn_in, 0);

    std::unique_ptr<Neighborhood> W_ar(Neighborhood::create(wlist_ar, sparsity_threshold, use_sparsity));
    std::unique_ptr<Neighborhood> W_ma(Neighborhood::create_neighbor(model_order.n_param_ma, wlist_ma, W_ar.get(), dim, sparsity_threshold, use_sparsity));
    std::unique_ptr<Neighborhood> W_covariates(Neighborhood::create_neighbor(model_order.n_param_cov, wlist_covariates, W_ar.get(), dim, sparsity_threshold, use_sparsity));

    // Weight the spatial terms by their coefficients
    param.set_param_vector(model_order);
    W_ar->set_parameter_matrices(param.ar_params);
    W_ma->set_parameter_matrices(param.ma_params);
    W_covariates->set_parameter_matrices(param.cov_params);

    // Advance the mean recursion and draw observations
    glmstarma_sim_internal(ts, link_values, initial_links, fam.get(), param.intercept, model_order, W_ar.get(), W_ma.get(), covariate_list, W_covariates.get(), burn_in);

    // Select the requested output window
    if(!return_burn_in){
        ts = ts.tail_cols(number_of_observations_in_time);
        link_values = link_values.tail_cols(number_of_observations_in_time);
    }
    Rcpp::List result = Rcpp::List::create(Rcpp::Named("observations") = ts, Rcpp::Named("link_values") = link_values, Rcpp::Named("model") = model, Rcpp::Named("parameters") = parameters);
    return result;
}

// Purpose
//   Advance the mean and dispersion recursions together and draw a response at each time point.
//
// Called by
//   - dglmstarma_sim_cpp() after allocating both model histories and weighting neighborhoods.
//
// Inputs and requirements
//   - All output buffers include burn-in and align by location and time.
//   - The initial link history covers the larger lag of the two models.
//   - The dispersion recurrence uses earlier pseudo-observations. Both recursions omit covariates
//     during burn-in.
//
// Result and effects
//   - Fills observations, mean links, pseudo-observations and dispersion values in place.
//   - For a negative-binomial mean, the draw uses converted count dispersion.
void dglmstarma_sim_internal(arma::mat &observations, arma::mat &link_values, arma::mat &pseudo_observations, arma::mat &dispersion_values,
                             const arma::mat &initial_link, const Family * mean_fam, const Family * disp_fam, const std::string &pseudo_obs_type,
                             const arma::vec &intercept_mean, const arma::vec &intercept_dispersion, 
                             const Orders &orders_mean, const Orders &orders_dispersion, 
                             Neighborhood* wlist_ar, Neighborhood* wlist_ma, Neighborhood* wlist_cov,
                             Neighborhood* wlist_ar_dispersion, Neighborhood* wlist_ma_dispersion, Neighborhood* wlist_covariates_dispersion,
                             const CovariateList &covariates_mean, const CovariateList &covariates_dispersion, 
                             const unsigned int &burn_in)
{
    const unsigned int dim = observations.n_rows;
    const unsigned int max_time_lag = initial_link.n_cols;

    arma::vec sample(dim);
    arma::vec temp_link(dim);
    arma::vec temp_expectation(dim);
    arma::vec temp_dispersion(dim);

    arma::mat initial_mean = mean_fam->inverse_link( initial_link ); 
    dispersion_values.head_cols(max_time_lag).fill(1.0);
    arma::mat dispersion_link_values(dim, observations.n_cols);
    dispersion_link_values.head_cols(max_time_lag) = disp_fam->link(dispersion_values.head_cols(max_time_lag));

    // Expand shared intercepts across locations
    arma::vec inter_mean = (intercept_mean.n_elem == 1) ? arma::vec(dim, arma::fill::value(intercept_mean(0))) : intercept_mean;
    arma::vec inter_dispersion = (intercept_dispersion.n_elem == 1) ? arma::vec(dim, arma::fill::value(intercept_dispersion(0))) : intercept_dispersion;
    
    // Seed response and pseudo-observation histories from the initial lags
    for(unsigned int t = 0; t < max_time_lag; t++)
    {
        check_interrupt_periodically(t);
        temp_expectation = initial_mean.col(t);
        temp_dispersion = dispersion_values.col(t);
        sample = mean_fam->sample(temp_expectation, temp_dispersion);
        observations.col(t) = sample;
        link_values.col(t) = initial_link.col(t);
        pseudo_observations.col(t) = (pseudo_obs_type == "deviance") ? mean_fam->deviance_residual(sample, temp_expectation) : mean_fam->pearson_residual(sample, temp_expectation);
    }
    // Covariate effects enter both recursions after burn-in.
    for (unsigned int t = max_time_lag; t < observations.n_cols; ++t)
    {
        const bool in_burn_in = t < burn_in;
        check_interrupt_periodically(t - (in_burn_in ? max_time_lag : burn_in));
        Model::calculate_link_value_at(t, link_values, observations, orders_mean, mean_fam, inter_mean,
                                       &covariates_mean, wlist_ar, wlist_ma, wlist_cov, in_burn_in);
        temp_expectation = mean_fam->inverse_link(link_values.col(t));

        Model::calculate_link_value_at(t, dispersion_link_values, pseudo_observations, orders_dispersion,
                                       disp_fam, inter_dispersion, &covariates_dispersion, wlist_ar_dispersion,
                                       wlist_ma_dispersion, wlist_covariates_dispersion, in_burn_in);
        temp_dispersion = disp_fam->inverse_link(dispersion_link_values.col(t));
        dispersion_values.col(t) = temp_dispersion;

        if(mean_fam->family_in_R == "negative_binomial")
        {
            temp_dispersion -= 1.0;
            temp_dispersion /= temp_expectation;
            temp_dispersion.clamp(0.0, arma::datum::inf);
        }
        
        sample = mean_fam->sample(temp_expectation, temp_dispersion);
        observations.col(t) = sample;
        pseudo_observations.col(t) = (pseudo_obs_type == "deviance") ? mean_fam->deviance_residual(sample, temp_expectation) : mean_fam->pearson_residual(sample, temp_expectation);
    }
}

// Purpose
//   Allocate and populate a native DGLM simulation.
//
// Called by
//   - The public dglmstarma.sim() wrapper after validating both model components.
//
// Inputs and requirements
//   - Normalized mean and dispersion models share the same locations and series length.
//   - Each component supplies its orders, coefficients, spatial weights and covariates.
//   - pseudo_observations_type selects the residual scale used in the dispersion recurrence.
//
// Result and effects
//   - Returns observations, links, pseudo-observations and dispersion with their specifications.
//   - The returned time axis follows the return_burn_in control.
// [[Rcpp::export]]
Rcpp::List dglmstarma_sim_cpp(const unsigned int& n_obs_in_time, const Rcpp::List& parameters_mean, const Rcpp::List &parameters_dispersion,
                              const Rcpp::List &mean_family, const Rcpp::List &dispersion_family,
                              const Rcpp::List& mean_model, const Rcpp::List& dispersion_model, const std::string &pseudo_observations_type, const Rcpp::List& wlist, 
                              const Rcpp::List &mean_covariates, const Rcpp::List &dispersion_covariates, const Rcpp::Nullable<Rcpp::List> wlist_past_mean,
                              const Rcpp::Nullable<Rcpp::List> wlist_covariates, const Rcpp::Nullable<Rcpp::List> wlist_ar_dispersion,
                              const Rcpp::Nullable<Rcpp::List> wlist_past_mean_dispersion, const Rcpp::Nullable<Rcpp::List> wlist_covariates_dispersion,
                              const Rcpp::List &control, const Rcpp::Nullable<Rcpp::S4> copula_obj_mean,
                              const unsigned int& n_start)
{
    const bool use_sparsity = Rcpp::as<bool>(control["use_sparsity"]);
    const bool return_burn_in = Rcpp::as<bool>(control["return_burn_in"]);
    const double sparsity_threshold = Rcpp::as<double>(control["sparsity_threshold"]);

    const unsigned int dim = Neighborhood::get_matrix_dim(wlist[0]);
    const unsigned int n_total = checked_dimension_sum(n_obs_in_time, n_start, "ntime + n_start");
    checked_matrix_elements(dim, n_total, "Simulation matrix");
    Orders orders_mean(mean_model, dim, n_obs_in_time);
    Orders orders_dispersion(dispersion_model, dim, n_obs_in_time);
    Parameter param_mean(parameters_mean, orders_mean);
    Parameter param_dispersion(parameters_dispersion, orders_dispersion);
    const unsigned int max_lag = std::max(orders_mean.max_time_lag, orders_dispersion.max_time_lag);
    const arma::mat initial_links = simulation_initial_links(control["init_link"], param_mean, dim, max_lag);

    std::unique_ptr<Family> mean_fam(Family::create(mean_family, copula_obj_mean));
    std::unique_ptr<Family> disp_fam(Family::create(dispersion_family));

    arma::mat ts(dim, n_total);
    arma::mat link_values(dim, n_total);
    arma::mat pseudo_observations(dim, n_total);
    arma::mat dispersion_values(dim, n_total);

    CovariateList covariates_mean(mean_covariates, n_obs_in_time, dim, n_start, 0);
    CovariateList covariates_dispersion(dispersion_covariates, n_obs_in_time, dim, n_start, 0);

    // Allocate dispersion weights only for a model with active non-intercept terms
    const bool const_dispersion_model = (orders_dispersion.n_param_ar == 0) && (orders_dispersion.n_param_ma == 0) && (orders_dispersion.n_param_cov == 0);

    std::unique_ptr<Neighborhood> W_ar_mean(Neighborhood::create(wlist, sparsity_threshold, use_sparsity));
    std::unique_ptr<Neighborhood> W_ma_mean(Neighborhood::create_neighbor(orders_mean.n_param_ma, wlist_past_mean, W_ar_mean.get(), ts.n_rows, sparsity_threshold, use_sparsity));
    std::unique_ptr<Neighborhood> W_covariates_mean(Neighborhood::create_neighbor(orders_mean.n_param_cov, wlist_covariates, W_ar_mean.get(), ts.n_rows, sparsity_threshold, use_sparsity));
    std::unique_ptr<Neighborhood> W_ar_dispersion;
    std::unique_ptr<Neighborhood> W_ma_dispersion;
    std::unique_ptr<Neighborhood> W_covariates_dispersion;
    if(!const_dispersion_model)
    {
        W_ar_dispersion.reset(Neighborhood::create_neighbor(orders_dispersion.n_param_ar, wlist_ar_dispersion, W_ar_mean.get(), ts.n_rows, sparsity_threshold, use_sparsity));
        W_ma_dispersion.reset(Neighborhood::create_neighbor(orders_dispersion.n_param_ma, wlist_past_mean_dispersion, W_ar_mean.get(), ts.n_rows, sparsity_threshold, use_sparsity));
        W_covariates_dispersion.reset(Neighborhood::create_neighbor(orders_dispersion.n_param_cov, wlist_covariates_dispersion, W_ar_mean.get(), ts.n_rows, sparsity_threshold, use_sparsity));
    }

    // Weight the active terms in both component models
    param_mean.set_param_vector(orders_mean);
    W_ar_mean->set_parameter_matrices(param_mean.ar_params);
    W_ma_mean->set_parameter_matrices(param_mean.ma_params);
    W_covariates_mean->set_parameter_matrices(param_mean.cov_params);
    param_dispersion.set_param_vector(orders_dispersion);
    if(!const_dispersion_model){
        W_ar_dispersion->set_parameter_matrices(param_dispersion.ar_params);
        W_ma_dispersion->set_parameter_matrices(param_dispersion.ma_params);
        W_covariates_dispersion->set_parameter_matrices(param_dispersion.cov_params);
    }
    

    // Advance both recursions and draw observations
    dglmstarma_sim_internal(ts, link_values, pseudo_observations, dispersion_values, initial_links, mean_fam.get(), disp_fam.get(), pseudo_observations_type,
                             param_mean.intercept, param_dispersion.intercept, orders_mean, orders_dispersion,
                             W_ar_mean.get(), W_ma_mean.get(), W_covariates_mean.get(),
                             W_ar_dispersion.get(), W_ma_dispersion.get(), W_covariates_dispersion.get(),
                             covariates_mean, covariates_dispersion, n_start);

    // Select the requested output window
    if(!return_burn_in)
    {
        ts = ts.tail_cols(n_obs_in_time);
        link_values = link_values.tail_cols(n_obs_in_time);
        pseudo_observations = pseudo_observations.tail_cols(n_obs_in_time);
        dispersion_values = dispersion_values.tail_cols(n_obs_in_time);
    }
    Rcpp::List result = Rcpp::List::create(Rcpp::Named("observations") = ts, 
                                            Rcpp::Named("link_values") = link_values, 
                                            Rcpp::Named("pseudo_observations") = pseudo_observations,
                                            Rcpp::Named("dispersion_values") = dispersion_values,
                                            Rcpp::Named("mean_model") = mean_model, 
                                            Rcpp::Named("dispersion_model") = dispersion_model,
                                            Rcpp::Named("parameters_mean") = parameters_mean, 
                                            Rcpp::Named("parameters_dispersion") = parameters_dispersion);

    return result;
}
