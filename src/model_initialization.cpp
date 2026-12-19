/*
-----------------------------------------------------------------------------
    File: model_initialization.cpp
    Purpose: Prepare starting links and coefficients and check the effective fit window
    Author: Steffen Maletz
    Last modified: 2026-12-17
-----------------------------------------------------------------------------
*/

#include "glmstarma.h"

// Purpose
//   Prepare the link history that precedes the first fitted time point.
//
// Called by
//   - glmstarma_cpp() and dglmstarma_cpp() before constructing the fit design.
//   - dglmstarma_cpp() again when it initializes a fit to pseudo-observations.
//
// Inputs and requirements
//   - ts contains observations by location and time. orders gives the required lag history.
//   - method is an explicit history or a rule based on the observations.
//   - glmstarma_cpp() resolves its parameter-based rule before calling this routine.
//
// Result and effects
//   - A location-by-lag matrix of starting links. The family supplies the observation transformation.
arma::mat Model::init_link(const Rcpp::RObject &method, const Orders &orders, const arma::mat &ts, const Family* fam)
{
    arma::mat linkvals(ts.n_rows, orders.max_time_lag);
    if(orders.n_param_ma > 0){
        if(Rf_isMatrix(method)){
            Rcpp::NumericMatrix init_values = Rcpp::as<Rcpp::NumericMatrix>( method );
            return Rcpp::as<arma::mat>( init_values );
        }
        Rcpp::CharacterVector init_method = Rcpp::as<Rcpp::CharacterVector>( method );
        arma::mat transformed_obs = fam->observation_trafo(ts);
        if(init_method[0] == "first_obs"){
            linkvals = transformed_obs.head_cols(orders.max_time_lag);
        } else if(init_method[0] == "mean" || init_method[0] == "transformed_mean"){
            arma::vec row_mean = init_method[0] == "mean" ? arma::mean(transformed_obs, 1) : fam->observation_trafo(arma::mean(ts, 1));
            for(unsigned int i = 0; i < orders.max_time_lag; i++)
            {
                linkvals.col(i) = row_mean;
            }
        }
    }
    return linkvals;
}

// Purpose
//   Create the native coefficient vector from an initialization rule or supplied estimates.
//
// Called by
//   - glmstarma_cpp() and dglmstarma_cpp() to prepare optimizer starting values.
//   - glmstarma_predict() and dglmstarma_predict() to pack saved coefficient lists.
//
// Inputs and requirements
//   - Use the normalized orders and the observations for this component.
//   - Automatic starts use the observation transformation and the family's coefficient restrictions.
//
// Result and effects
//   - Coefficients in feedback, intercept, autoregression and covariate order.
//   - The random initialization rule consumes draws from the R random-number stream.
arma::vec Model::init_param(const Rcpp::RObject &method, const Orders &orders, const arma::mat &ts, const Family* fam)
{
    arma::vec intercept;
    arma::mat autoregressive_params;
    arma::mat moving_average_params;
    arma::mat covariate_params;

    if(Rcpp::is<Rcpp::List>(method)){
        Rcpp::List initial_parameters = Rcpp::as<Rcpp::List>( method );
        Rcpp::NumericVector intercept_vector = initial_parameters["intercept"];
        intercept = Rcpp::as<arma::vec>(intercept_vector);

        if(orders.n_param_ar > 0){
            Rcpp::NumericMatrix temp_ar = initial_parameters["past_obs"];
            autoregressive_params = Rcpp::as<arma::mat>(temp_ar);
        }

        if(orders.n_param_ma > 0){
            Rcpp::NumericMatrix temp_ma = initial_parameters["past_mean"];
            moving_average_params = Rcpp::as<arma::mat>(temp_ma);
        }

        if(orders.n_param_cov > 0){
            Rcpp::NumericMatrix temp_cov = initial_parameters["covariates"];
            covariate_params = Rcpp::as<arma::mat>(temp_cov);
        }
    }  else if(Rcpp::is<Rcpp::NumericVector>(method)){
        Rcpp::NumericVector initial_parameters = Rcpp::as<Rcpp::NumericVector>( method );
        arma::vec params = Rcpp::as<arma::vec>(initial_parameters);
        return params;
    } else {
        Rcpp::CharacterVector init_method = Rcpp::as<Rcpp::CharacterVector>( method );
        // Create param-matrices:
        intercept = arma::vec(orders.n_param_intercept);
        if(orders.n_param_ar > 0){
            autoregressive_params = arma::mat(orders.autoregressive_orders.n_rows, orders.autoregressive_orders.n_cols);
        }
        if(orders.n_param_ma > 0){
            moving_average_params = arma::mat(orders.moving_average_orders.n_rows, orders.moving_average_orders.n_cols);
        }
        if(orders.n_param_cov > 0){
            covariate_params = arma::mat(orders.covariate_orders.n_rows, orders.covariate_orders.n_cols);
        }

        double param_sum = 0.0;
        if(init_method[0] == "zero"){
            if(fam->only_positive_parameters){
                if(orders.n_param_ar > 0){
                    autoregressive_params.elem(orders.which_autoregressive_orders).fill( 1.0 / (orders.n_param_ar + orders.n_param_ma + 10.0) );
                    param_sum += arma::accu(autoregressive_params);
                }
                if(orders.n_param_ma > 0){
                    moving_average_params.elem(orders.which_moving_average_orders).fill( 1.0 / (orders.n_param_ar + orders.n_param_ma + 10.0) );
                    param_sum += arma::accu(moving_average_params);
                }
                if(orders.n_param_cov > 0){
                    covariate_params.elem(orders.which_covariate_orders).fill( 1.0 );
                }
            }
        } else if(init_method[0] == "random"){
            if(fam->only_positive_parameters){
                if(orders.n_param_ar > 0){
                    autoregressive_params.elem(orders.which_autoregressive_orders) = arma::randu(orders.n_param_ar, arma::distr_param(0.0, 1.0 / (orders.n_param + orders.n_param_ma)));
                    param_sum += arma::accu(autoregressive_params);
                }
                if(orders.n_param_ma > 0){
                    moving_average_params.elem(orders.which_moving_average_orders) = arma::randu(orders.n_param_ma, arma::distr_param(0.0, 1.0 / (orders.n_param + orders.n_param_ma)));
                    param_sum += arma::accu(moving_average_params);
                }
                if(orders.n_param_cov > 0){
                    covariate_params.elem(orders.which_covariate_orders).randu();
                }
            } else {
                if(orders.n_param_ar > 0){
                    autoregressive_params.elem(orders.which_autoregressive_orders) = arma::randu(orders.n_param_ar, arma::distr_param(-1.0 / (orders.n_param + orders.n_param_ma), 1.0 / (orders.n_param + orders.n_param_ma)));
                    param_sum += arma::accu(autoregressive_params);
                }
                if(orders.n_param_ma > 0){
                    moving_average_params.elem(orders.which_moving_average_orders) = arma::randu(orders.n_param_ma, arma::distr_param(-1.0 / (orders.n_param + orders.n_param_ma), 1.0 / (orders.n_param + orders.n_param_ma)));
                    param_sum += arma::accu(moving_average_params);
                }
                if(orders.n_param_cov > 0){
                    covariate_params.elem(orders.which_covariate_orders) = arma::randu(orders.n_param_cov, arma::distr_param(-1.0, 1.0 ));
                }
            }
        }
        arma::mat transformed_obs = fam->observation_trafo( ts );
        if(orders.intercepts_equal){
            intercept(0) = (1.0 - param_sum) * arma::mean(arma::mean(transformed_obs));
        } else {
            intercept = (1.0 - param_sum) * arma::mean(transformed_obs, 1);
        }
    }

    arma::vec parameter(orders.n_param);
    if(orders.n_param_ma > 0){
        parameter.head(orders.n_param_ma) = moving_average_params.elem( orders.which_moving_average_orders );
    }
    parameter.subvec(orders.n_param_ma, orders.n_param_ma + orders.n_param_intercept - 1) = intercept;
    if(orders.n_param_ar > 0){
        parameter.subvec(orders.n_param_ma + orders.n_param_intercept, orders.n_param_ma + orders.n_param_intercept + orders.n_param_ar - 1) = autoregressive_params.elem( orders.which_autoregressive_orders );
    }
    if(orders.n_param_cov > 0){
        parameter.tail( orders.n_param_cov ) = covariate_params.elem( orders.which_covariate_orders );
    }
    return parameter;
}

// Purpose
//   Reject effective fit windows that cannot support the number of coefficients.
//
// Called by
//   - glmstarma_cpp() for its fit and dglmstarma_cpp() for the initial mean, refit and dispersion windows.
//
// Inputs and requirements
//   - times counts usable columns after lags. locations is the number of observations in each column.
//   - model_part identifies the fit component in the error message.
//
// Result and effects
//   - The checked product of locations and times.
arma::uword Model::check_fit_observations(arma::uword locations, unsigned int times,
                                         unsigned int coefficients, const char *model_part)
{
    const auto observations = checked_matrix_elements(locations, times, "Effective observation count");
    if (observations < coefficients) {
        Rcpp::stop("%s has too few effective observations (%s observations, %u coefficients).",
                   model_part, std::to_string(observations).c_str(), coefficients);
    }
    return observations;
}

// Purpose
//   Check that a residual-based dispersion estimate has a positive denominator.
//
// Called by
//   - glmstarma_cpp() when estimating dispersion and dglmstarma_cpp() for the constant-dispersion moment fit.
//
// Inputs and requirements
//   - observations is the effective count. coefficients is the number of estimated parameters.
//   - model_part identifies the estimator in the error message.
//
// Result and effects
//   - Positive residual degrees of freedom before any location-specific division.
double Model::check_residual_degrees_of_freedom(arma::uword observations, unsigned int coefficients,
                                                const char *model_part)
{
    if (observations <= coefficients) {
        Rcpp::stop("%s requires positive residual degrees of freedom to estimate dispersion (%s observations, %u coefficients).",
                   model_part, std::to_string(observations).c_str(), coefficients);
    }
    return static_cast<double>(observations - coefficients);
}
