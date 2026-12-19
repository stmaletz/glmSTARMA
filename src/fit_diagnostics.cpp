/*
-----------------------------------------------------------------------------
    File: fit_diagnostics.cpp
    Purpose: Compute sandwich covariance and diagnostics at the accepted fit
    Author: Steffen Maletz
    Last modified: 2026-12-17
-----------------------------------------------------------------------------
*/

#include "glmstarma.h"

// Purpose
//   Compute the sandwich covariance from scores combined over locations within each time point.
//
// Called by
//   - Model::append_fit_diagnostics() after Model::log_likelihood() has updated the design.
//
// Inputs and requirements
//   - ts_vec, the fitted links, derivatives and information refer to the same effective time window.
//   - The information matrix must be finite and invertible by the positive-definite solver.
//
// Result and effects
//   - The coefficient covariance before scaling by the number of fitted time points.
arma::mat Model::variance_estimation(const arma::vec &ts_vec, const Design &design,
                                     const Family *family, const arma::mat &information,
                                     const Orders *orders, const char *model_part)
{
    if (!information.is_finite()) {
        Rcpp::stop("The %s information matrix is non-finite.", model_part);
    }
    arma::mat variance;
    if (!arma::inv_sympd(variance, information / orders->n_obs_effective, arma::inv_opts::no_ugly) ||
        !variance.is_finite()) {
        Rcpp::stop("The %s information matrix is singular or not positive definite.", model_part);
    }

    const arma::vec link_values = arma::vectorise(design.link_vals.tail_cols(orders->n_obs_effective));
    arma::vec fitted_values = family->inverse_link( link_values ) ;
    arma::vec residuals = ts_vec - fitted_values;
    arma::vec dispersion_(link_values.n_elem);
    if(family->const_dispersion)
    {
        dispersion_.fill(family->dispersion);
    } else {
        if(family->dispersion_matrix.n_cols > 1)
        {
            dispersion_ = arma::vectorise(family->dispersion_matrix.tail_cols(orders->n_obs_effective));
        } else {
            dispersion_ = arma::repmat(family->dispersion_matrix.col(0), orders->n_obs_effective, 1);
        }
    }
    residuals = family->derivative_inverse_link( link_values ) % residuals;
    residuals = residuals / family->variance_fun(fitted_values, dispersion_);

    // The final information calculation already updated the derivatives at the fitted parameters.
    const arma::mat &derivatives = design.derivatives();
    arma::mat H(derivatives.n_cols, derivatives.n_cols, arma::fill::zeros);
    const arma::uword locations = design.link_vals.n_rows;
    arma::vec time_score(derivatives.n_cols);
    for (arma::uword t = 0; t < orders->n_obs_effective; ++t)
    {
        check_interrupt_periodically(t);
        const arma::uword first = t * locations;
        const arma::uword last = first + locations - 1;
        const auto time_residuals = residuals.subvec(first, last);
        for (arma::uword j = 0; j < derivatives.n_cols; ++j) {
            time_score(j) = arma::dot(derivatives.col(j).rows(first, last), time_residuals);
        }
        H += time_score * time_score.t();
    }
    H /= orders->n_obs_effective;
    return (variance * H * variance);
};

// Purpose
//   Calculate the reported fit diagnostics for one accepted component.
//
// Called by
//   - glmstarma_cpp() for the GLM fit.
//   - dglmstarma_cpp() for the mean fit and an optimized dispersion fit.
//
// Inputs and requirements
//   - design, orders and ts_vec describe the effective window for this component.
//   - original_times supplies the full time axis for likelihood scaling.
//   - observations counts individual observations in the effective window for BIC.
//
// Result and effects
//   - Refreshes fitted links and derivatives in design.
//   - Appends likelihood, score, information, covariance, criteria and fitting matrices to result.
//   - Returns this component's QIC penalty for the joint DGLM criterion.
double Model::append_fit_diagnostics(Rcpp::List &result, const arma::vec &coefficients,
                                     const arma::vec &ts_vec, Design &design, const Orders &orders,
                                     Neighborhood *W_ma, const Family &family, arma::uword observations,
                                     arma::uword original_times, const char *model_part)
{
    const unsigned int fit_times = orders.n_obs_effective;
    arma::vec score(coefficients.n_elem);
    arma::mat information(coefficients.n_elem, coefficients.n_elem);
    double likelihood = log_likelihood(coefficients, score, information, ts_vec, &design,
                                       &orders, W_ma, &family, true, true, fit_times);
    likelihood /= fit_times;
    likelihood *= original_times;
    const arma::mat variance = variance_estimation(ts_vec, design, &family, information,
                                                    &orders, model_part);
    const arma::mat qic_covariance = information * variance / fit_times;
    const double effective_parameters = arma::trace(qic_covariance);

    result["log_likelihood"] = likelihood;
    result["score"] = score;
    result["information"] = information;
    result["variance_estimation"] = variance;
    result["aic"] = -2.0 * likelihood + 2.0 * orders.n_param;
    result["bic"] = -2.0 * likelihood + std::log(static_cast<double>(observations)) * orders.n_param;
    result["qic"] = -2.0 * likelihood + 2.0 * effective_parameters;
    result["design_matrix"] = design.design_matrix;
    result["derivatives"] = design.derivatives();
    return 2.0 * effective_parameters;
}
