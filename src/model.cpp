/*
-----------------------------------------------------------------------------
    File: model.cpp
    Purpose: Evaluate the fitted objective and advance the simulation and forecast recursion
    Author: Steffen Maletz
    Last modified: 2026-12-17
-----------------------------------------------------------------------------
*/

#include "glmstarma.h"

// Purpose
//   Evaluate fitted links and synchronize feedback weights with the current coefficients.
//
// Called by
//   - Model::log_likelihood() before evaluating the objective.
//   - optim_model::valid_means() for start and result checks.
//   - The mean and dispersion backtracking objectives in dglmstarma_cpp().
//
// Inputs and requirements
//   - x follows the native coefficient order. design and orders describe the same fit window.
//   - W_ma is required when the model includes feedback.
//
// Result and effects
//   - Updates the design and feedback weights and returns the effective links in column order.
arma::vec Model::update_fit_links(const arma::vec &x, Design *design, const Orders *orders,
                                 Neighborhood *W_ma, const Family *family)
{
    if (orders->n_param_ma > 0) {
        design->set_feedback_weights(x, *orders, *W_ma);
    }
    return design->update_design(x, orders, family, W_ma);
}

// Purpose
//   Evaluate the fitted objective and its requested derivatives at one coefficient vector.
//
// Called by
//   - The optim and NLopt callbacks in fitting.cpp.
//   - Model::append_fit_diagnostics() at the accepted fit.
//
// Inputs and requirements
//   - ts_vec is stacked by time, with locations contiguous within each time point.
//   - n_obs selects the last fitted time columns. Dispersion can be shared or vary by location or time.
//   - calc_score and calc_information select the output buffers to fill.
//
// Result and effects
//   - Returns the summed log-likelihood and refreshes the link state in design.
//   - For invalid fitted means it returns negative infinity and zeros the requested outputs.
double Model::log_likelihood(const arma::vec &x, arma::vec &score, arma::mat &information,
                             const arma::vec &ts_vec, Design * design, const Orders * orders,
                             Neighborhood * W_ma, const Family * family, bool calc_score,
                             bool calc_information, const unsigned int &n_obs)
{
    Rcpp::checkUserInterrupt();
    const arma::uword n_obs_calc = static_cast<arma::uword>(n_obs) * design->link_vals.n_rows;
    arma::vec link_values = update_fit_links(x, design, orders, W_ma, family);
    arma::vec fitted_values = family->inverse_link(link_values);
    if (!family->valid_fit_expectation(fitted_values)) {
        if (calc_score) score.zeros(orders->n_param);
        if (calc_information) information.zeros(orders->n_param, orders->n_param);
        return R_NegInf;
    }
    if (n_obs_calc != fitted_values.n_elem) {
        link_values = link_values.tail(n_obs_calc);
        fitted_values = fitted_values.tail(n_obs_calc);
    }
    const auto observations = ts_vec.tail(n_obs_calc);
    double log_like;
    if (family->const_dispersion) {
        // Use the same dispersion for every observation.
        const double dispersion = family->dispersion;
        log_like = family->sum_log_likelihood(observations, fitted_values,
                                             [dispersion](arma::uword) { return dispersion; });
    } else if (family->dispersion_matrix.n_cols == 1) {
        const auto &dispersion = family->dispersion_matrix;
        // Select dispersion by location using `i`, the offset in the stacked observations.
        log_like = family->sum_log_likelihood(observations, fitted_values,
                                             [&](arma::uword i) { return dispersion[i % dispersion.n_rows]; });
    } else {
        // The fit uses the most recent n_obs columns, in column-major order.
        const auto &dispersion = family->dispersion_matrix;
        const double *values = dispersion.colptr(dispersion.n_cols - n_obs);
        // Read dispersion at offset `i` in the matching window.
        log_like = family->sum_log_likelihood(observations, fitted_values,
                                             [values](arma::uword i) { return values[i]; });
    }

    if(calc_score || calc_information)
    {
        arma::vec dispersion_;
        if (family->const_dispersion) {
            dispersion_.set_size(n_obs_calc);
            dispersion_.fill(family->dispersion);
        } else if (family->dispersion_matrix.n_cols == 1) {
            dispersion_ = arma::repmat(family->dispersion_matrix.col(0), n_obs, 1);
        } else {
            dispersion_ = arma::vectorise(family->dispersion_matrix.tail_cols(n_obs));
        }
        design->update_derivative(orders, W_ma, family);
        const arma::mat &derivatives = design->derivatives();
        arma::vec residuals = ts_vec.tail(n_obs_calc) - fitted_values;
        const arma::mat inverse_link_derivative = family->derivative_inverse_link(link_values);
        arma::vec middle = inverse_link_derivative / family->variance_fun(fitted_values, dispersion_);
        residuals = middle % residuals;
        residuals = residuals.tail(n_obs_calc);

        if(calc_score)
        {
            score = (residuals.t() * derivatives.tail_rows(n_obs_calc)).t();
        }
        if(calc_information)
        {
            middle %= inverse_link_derivative;
            arma::mat weighted_derivatives = derivatives.tail_rows(n_obs_calc);
            weighted_derivatives.each_col() %= middle;
            information = derivatives.tail_rows(n_obs_calc).t() * weighted_derivatives;
        }
    }
    return log_like;
};

// Purpose
//   Advance the model recursion by one time point outside fitting.
//
// Called by
//   - glmstarma_sim_internal() and dglmstarma_sim_internal() during simulation.
//   - glmstarma_predict() and dglmstarma_predict() during forecasting.
//
// Inputs and requirements
//   - ts and link_values already hold the lagged columns required at t.
//   - The spatial weight objects already contain their coefficient-weighted matrices.
//   - covariate_time_offset maps a forecast buffer index back to the covariate time axis.
//   - Simulation sets ignore_covariates for burn-in.
//
// Result and effects
//   - Writes the new linear predictor to column t of link_values.
void Model::calculate_link_value_at(unsigned int t, arma::mat &link_values, const arma::mat &ts,
                                    const Orders &model_orders, const Family * fam, const arma::vec &intercept,
                                    const CovariateList * covariates, const Neighborhood * W_ar,
                                    const Neighborhood * W_ma, const Neighborhood * W_covariates,
                                    const bool &ignore_covariates, unsigned int covariate_time_offset)
{
    // link_values.col(t) = intercept;
    arma::vec temp_link(ts.n_rows);
    arma::vec temp(ts.n_rows);

    for(unsigned int i = 0; i < model_orders.ma_time_lags.n_elem; i++)
    {
        temp = link_values.col(t - model_orders.ma_time_lags(i));
        temp = fam->link_trafo( temp );
        temp_link += W_ma->multiply_param_with_x(i, temp);
    }
    temp_link += intercept;
    for(unsigned int i = 0; i < model_orders.ar_time_lags.n_elem; i++)
    {
        temp = fam->observation_trafo( ts.col(t - model_orders.ar_time_lags(i)) );
        temp_link += W_ar->multiply_param_with_x(i, temp);
    }
    if(!ignore_covariates)
    {
        for(unsigned int i = 0; i < model_orders.covariate_orders.n_cols; i++)
        {
            temp = covariates->get_values_at(i, t + covariate_time_offset);
            temp_link += W_covariates->multiply_param_with_x(i, temp);
        }
    }
    link_values.col(t) = temp_link;
}
