/*
-----------------------------------------------------------------------------
    File: predict.cpp
    Purpose: Forecast GLM and DGLM models from their fitted histories
    Author: Steffen Maletz
    Last modified: 2026-12-17
-----------------------------------------------------------------------------
*/

#include "glmstarma.h"

// Purpose
//   Copy already known responses into the beginning of the forecast window.
//
// Called by
//   - glmstarma_predict() and dglmstarma_predict() after allocating their observation histories.
//
// Inputs and requirements
//   - series holds n_history history columns followed by space for the forecast.
//   - new_obs is optional and its rows must match the locations in series.
//
// Result and effects
//   - Copies supplied columns in place and returns their count.
//   - The recursion uses that count to distinguish known responses from predicted ones.
static unsigned int copy_new_observations(arma::mat &series, arma::uword n_history,
                                          const Rcpp::Nullable<arma::mat> &new_obs)
{
    if(new_obs.isNull()) {
        return 0;
    }
    const arma::mat observations = Rcpp::as<arma::mat>(new_obs);
    if(observations.n_rows != series.n_rows || observations.n_cols > series.n_cols - n_history) {
        Rcpp::stop("newobs dimensions do not match the locations and forecast horizon.");
    }
    if(observations.n_cols > 0) {
        series.cols(n_history, n_history + observations.n_cols - 1) = observations;
    }
    return observations.n_cols;
}

// Purpose
//   Forecast a fitted GLM using the required lags from its stored observation and link history.
//
// Called by
//   - predict.glmstarma() after matching historical and future covariates.
//
// Inputs and requirements
//   - The fitted response, model and coefficients share the same location and time axes.
//   - new_obs can provide observed responses for the first forecast steps.
//   - Sampling uses the response-scale family with constant dispersion.
//
// Result and effects
//   - Returns one matrix of link, response or sampled predictions according to pred_type.
// [[Rcpp::export]]
arma::mat glmstarma_predict(const unsigned int &n_ahead, const std::string &pred_type, const arma::mat &ts, const Rcpp::List &covariate_list,
    const Rcpp::List &model, const Rcpp::List &wlist_ar, const Rcpp::Nullable<Rcpp::List> wlist_ma, const Rcpp::Nullable<Rcpp::List> wlist_covariates, 
    const Rcpp::List &family, const Rcpp::Nullable<Rcpp::List> &new_covariates, const Rcpp::Nullable<arma::mat> &new_obs, const arma::mat &fitted_values, const Rcpp::List &control,
    const Rcpp::List &parameter_est, Rcpp::Nullable<Rcpp::S4> copula_obj)
{
    const bool use_sparsity = Rcpp::as<bool>(control["use_sparsity"]);
    const double sparsity_threshold = Rcpp::as<double>(control["sparsity_threshold"]);

    // Model orders and covariates on the original time axis
    const unsigned int n_obs = checked_dimension_sum(ts.n_cols, n_ahead, "Observed time points + n.ahead");
    const unsigned int dim = ts.n_rows;
    CovariateList covariates(covariate_list, ts.n_cols, dim, 0, 0);
    Orders orders(model, dim, n_obs);

    // Attach future covariates when supplied
    if(orders.n_param_cov > 0 && covariates.has_time_variant_covariates() && new_covariates.isNull())
    {
        Rcpp::warning("The model includes time-variant covariates, but no new covariate values were provided. The last known values will be used for prediction.");
    }
    if(orders.n_param_cov > 0 && !new_covariates.isNull())
    {
        Rcpp::List new_covariates_list(new_covariates);
        CovariateList newx(new_covariates_list, n_ahead, dim, 0, 0);
        covariates.append_covariate_values(newx);
    }

    const auto sampling_copula = pred_type == "sample" ? copula_obj :
        Rcpp::Nullable<Rcpp::S4>(R_NilValue);
    std::unique_ptr<Family> fam(Family::create(family, sampling_copula));
    if(pred_type == "sample" && !fam->const_dispersion)
    {
        Rcpp::stop("Prediction by sampling is only supported for models with constant dispersion parameter.");
    }    

    // Prepare coefficient-weighted spatial terms
    std::unique_ptr<Neighborhood> W_ar(Neighborhood::create(wlist_ar, sparsity_threshold, use_sparsity));
    std::unique_ptr<Neighborhood> W_ma(Neighborhood::create_neighbor(orders.n_param_ma, wlist_ma, W_ar.get(), dim, sparsity_threshold, use_sparsity));
    std::unique_ptr<Neighborhood> W_covariates(Neighborhood::create_neighbor(orders.n_param_cov, wlist_covariates, W_ar.get(), dim, sparsity_threshold, use_sparsity));

    arma::vec param_est = Model::init_param(parameter_est, orders, ts, fam.get());
    arma::vec intercept(orders.n_param_intercept);
    arma::mat ar_params(orders.autoregressive_orders.n_rows, orders.autoregressive_orders.n_cols);
    arma::mat ma_params(orders.moving_average_orders.n_rows, orders.moving_average_orders.n_cols);
    arma::mat cov_params(orders.covariate_orders.n_rows, orders.covariate_orders.n_cols);
    Parameter::create_param_matrices(param_est, orders, intercept, ar_params, ma_params, cov_params);
    W_ar->set_parameter_matrices(ar_params);
    W_ma->set_parameter_matrices(ma_params);
    W_covariates->set_parameter_matrices(cov_params);
    const arma::vec inter = (intercept.n_elem == 1) ? arma::vec(ts.n_rows).fill(intercept(0)) : intercept;

    // Retain the lag columns needed to begin prediction
    const unsigned int history = orders.max_time_lag;
    if (history > ts.n_cols || fitted_values.n_rows != ts.n_rows || fitted_values.n_cols != ts.n_cols) {
        Rcpp::stop("Fitted values and lags must match the observed time series.");
    }
    const unsigned int window = history + n_ahead;
    checked_matrix_elements(ts.n_rows, window, "Prediction matrix");
    arma::mat ts_extended(ts.n_rows, window, arma::fill::zeros);
    if (orders.n_param_ar > 0) {
        const auto ar_history = orders.ar_time_lags.max();
        ts_extended.cols(history - ar_history, history - 1) = ts.tail_cols(ar_history);
    }
    arma::mat link_values_extended(ts.n_rows, window, arma::fill::zeros);
    if (orders.max_ma_lag > 0) {
        link_values_extended.cols(history - orders.max_ma_lag, history - 1) =
            fam->link(fitted_values.tail_cols(orders.max_ma_lag));
    }
    arma::mat predictions(ts.n_rows, n_ahead, arma::fill::zeros);


    const unsigned int n_new_obs = copy_new_observations(ts_extended, history, new_obs);
    // Covariates still use the original time axis.
    const unsigned int covariate_time_offset = ts.n_cols - history;

    // Advance the GLM forecast and preserve any supplied responses
    for(unsigned int t = history; t < window; t++)
    {
        const unsigned int step = t - history;
        check_interrupt_periodically(step);
        Model::calculate_link_value_at(t, link_values_extended, ts_extended, orders, fam.get(), inter, &covariates, W_ar.get(), W_ma.get(), W_covariates.get(), false, covariate_time_offset);
        arma::vec prediction = link_values_extended.col(t);
        prediction = (pred_type != "link") ? fam->inverse_link(prediction) : prediction;
        prediction = (pred_type == "sample") ? fam->sample(prediction) : prediction; // TODO: Dispersion beachten
        predictions.col(step) = prediction;
        if(step >= n_new_obs)
        {
            ts_extended.col(t) = (pred_type == "link") ? fam->inverse_link(prediction) : prediction;
        }
    }


    return predictions;
}

// Purpose
//   Advance the fitted mean and dispersion models across a common forecast window.
//
// Called by
//   - predict.dglmstarma() after checking covariates for both fitted components.
//
// Inputs and requirements
//   - The observed and pseudo-observed histories align at their last time point.
//   - Negative-binomial dispersion feedback uses the stored dispersion links.
//   - Future covariates and observed responses can be supplied for the forecast window.
//
// Result and effects
//   - Returns the mean and dispersion prediction matrices.
//   - Known or sampled responses supply the residual-based pseudo-observations for later forecast
//     steps.
// [[Rcpp::export]]
Rcpp::List dglmstarma_predict(const unsigned int &n_ahead, const std::string &pred_type_mean, const std::string &pred_type_dispersion, 
    const arma::mat &ts, const Rcpp::List &mean_model, const Rcpp::List &dispersion_model, const std::string &pseudo_obs_type,
    const Rcpp::List &mean_family, const Rcpp::List &dispersion_family, const Rcpp::List &wlist,
    const Rcpp::List &mean_covariates, const Rcpp::List &dispersion_covariates,
    const arma::mat &pseudo_observations, const Rcpp::Nullable<Rcpp::List> wlist_past_mean,
    const Rcpp::Nullable<Rcpp::List> wlist_covariates, const Rcpp::Nullable<Rcpp::List> wlist_ar_dispersion,
    const Rcpp::Nullable<Rcpp::List> wlist_past_mean_dispersion, const Rcpp::Nullable<Rcpp::List> wlist_covariates_dispersion,
    const Rcpp::List &parameter_est_mean, const Rcpp::List &parameter_est_dispersion, const Rcpp::Nullable<Rcpp::List> &covariate_list_mean_new,
    const Rcpp::Nullable<Rcpp::List> &covariate_list_dispersion_new, const Rcpp::Nullable<arma::mat> new_obs_mean,  
    const arma::mat &fitted_values_mean, const arma::mat &fitted_values_dispersion, const Rcpp::List &control,
    const Rcpp::Nullable<Rcpp::S4> copula_obj_mean, const Rcpp::Nullable<arma::mat> &dispersion_link_history)
{
    const bool use_sparsity = Rcpp::as<bool>(control["use_sparsity"]);
    const double sparsity_threshold = Rcpp::as<double>(control["sparsity_threshold"]);

    // Align the mean and dispersion histories to a single forecast window
    const unsigned int n_obs_mean = checked_dimension_sum(ts.n_cols, n_ahead, "Observed time points + n.ahead");
    const unsigned int dim = ts.n_rows;
    const arma::uword n_history = ts.n_cols;
    if(pseudo_observations.n_cols > n_history || fitted_values_dispersion.n_cols > n_history)
    {
        Rcpp::stop("Dispersion history cannot be longer than the observed time series.");
    }
    const unsigned int n_obs_dispersion = pseudo_observations.n_cols + n_ahead;

    // CovariateList covariates_mean(mean_covariates, n_obs_mean, dim, 0, 0);
    CovariateList covariates_mean(mean_covariates, ts.n_cols, dim, 0, 0);
    Orders orders_mean(mean_model, dim, n_obs_mean);
    CovariateList covariates_dispersion(dispersion_covariates, n_history, dim, 0, 0);
    Orders orders_dispersion(dispersion_model, dim, n_obs_dispersion);
    const unsigned int history = std::max(orders_mean.max_time_lag, orders_dispersion.max_time_lag);
    if (history > n_history || fitted_values_mean.n_cols > n_history) {
        Rcpp::stop("Fitted values and lags must match the observed time series.");
    }
    const unsigned int window = history + n_ahead;
    checked_matrix_elements(dim, window, "Prediction matrix");
    const unsigned int covariate_time_offset = n_history - history;
    const bool negative_binomial = Rcpp::as<std::string>(mean_family["distribution"]) == "negative_binomial";
    arma::mat historical_dispersion_link;
    if(negative_binomial && orders_dispersion.n_param_ma > 0)
    {
        if(dispersion_link_history.isNull()) {
            Rcpp::stop("Prediction with negative binomial dispersion feedback requires stored dispersion link values.");
        }
        Rcpp::traits::input_parameter<const arma::mat &>::type input(dispersion_link_history.get());
        const arma::mat &stored_links = input;
        if(stored_links.n_rows != dim ||
           stored_links.n_cols < orders_dispersion.max_ma_lag ||
           stored_links.n_cols > n_history) {
            Rcpp::stop("Stored dispersion link values do not match the observed time series and feedback lags.");
        }
        historical_dispersion_link = stored_links.tail_cols(orders_dispersion.max_ma_lag);
    }

    // Attach future covariates to each component
    if(orders_mean.n_param_cov > 0 && covariates_mean.has_time_variant_covariates() && covariate_list_mean_new.isNull())
    {
        Rcpp::warning("The mean model includes time-variant covariates, but no new covariate values were provided. The last known values will be used for prediction.");
    }
    if(orders_dispersion.n_param_cov > 0 && covariates_dispersion.has_time_variant_covariates() && covariate_list_dispersion_new.isNull())
    {
        Rcpp::warning("The dispersion model includes time-variant covariates, but no new covariate values were provided. The last known values will be used for prediction.");
    }
    if(orders_mean.n_param_cov > 0 && covariate_list_mean_new.isNotNull())
    {
        Rcpp::List new_covariates_list(covariate_list_mean_new);
        CovariateList newx(new_covariates_list, n_ahead, dim, 0, 0);
        covariates_mean.append_covariate_values(newx);
    }
    if(orders_dispersion.n_param_cov > 0 && covariate_list_dispersion_new.isNotNull())
    {
        Rcpp::List new_covariates_list(covariate_list_dispersion_new);
        CovariateList newx(new_covariates_list, n_ahead, dim, 0, 0);
        covariates_dispersion.append_covariate_values(newx);
    }
    std::unique_ptr<Family> fam_dispersion(Family::create(dispersion_family));
    const auto sampling_copula = pred_type_mean == "sample" ? copula_obj_mean :
        Rcpp::Nullable<Rcpp::S4>(R_NilValue);
    std::unique_ptr<Family> fam_mean(Family::create(mean_family, sampling_copula));
    // Prepare weights and coefficients for both recursions
    std::unique_ptr<Neighborhood> W_ar_mean(Neighborhood::create(wlist, sparsity_threshold, use_sparsity));
    std::unique_ptr<Neighborhood> W_ma_mean(Neighborhood::create_neighbor(orders_mean.n_param_ma, wlist_past_mean, W_ar_mean.get(), dim, sparsity_threshold, use_sparsity));
    std::unique_ptr<Neighborhood> W_covariates_mean(Neighborhood::create_neighbor(orders_mean.n_param_cov, wlist_covariates, W_ar_mean.get(), dim, sparsity_threshold, use_sparsity));
    std::unique_ptr<Neighborhood> W_ar_dispersion(Neighborhood::create_neighbor(orders_dispersion.n_param_ar, wlist_ar_dispersion, W_ar_mean.get(), dim, sparsity_threshold, use_sparsity));
    std::unique_ptr<Neighborhood> W_ma_dispersion(Neighborhood::create_neighbor(orders_dispersion.n_param_ma, wlist_past_mean_dispersion, W_ar_mean.get(), dim, sparsity_threshold, use_sparsity));
    std::unique_ptr<Neighborhood> W_covariates_dispersion(Neighborhood::create_neighbor(orders_dispersion.n_param_cov, wlist_covariates_dispersion, W_ar_mean.get(), dim, sparsity_threshold, use_sparsity));

    arma::vec param_est_mean = Model::init_param(parameter_est_mean, orders_mean, ts, fam_mean.get());
    arma::vec intercept_mean(orders_mean.n_param_intercept);
    arma::mat ar_params_mean(orders_mean.autoregressive_orders.n_rows, orders_mean.autoregressive_orders.n_cols);
    arma::mat ma_params_mean(orders_mean.moving_average_orders.n_rows, orders_mean.moving_average_orders.n_cols);
    arma::mat cov_params_mean(orders_mean.covariate_orders.n_rows, orders_mean.covariate_orders.n_cols);
    Parameter::create_param_matrices(param_est_mean, orders_mean, intercept_mean, ar_params_mean, ma_params_mean, cov_params_mean);
    W_ar_mean->set_parameter_matrices(ar_params_mean);
    W_ma_mean->set_parameter_matrices(ma_params_mean);
    W_covariates_mean->set_parameter_matrices(cov_params_mean);
    const arma::vec inter_mean = (intercept_mean.n_elem == 1) ? arma::vec(ts.n_rows).fill(intercept_mean(0)) : intercept_mean;

    arma::vec param_est_dispersion = Model::init_param(parameter_est_dispersion, orders_dispersion, pseudo_observations, fam_dispersion.get());
    arma::vec intercept_dispersion(orders_dispersion.n_param_intercept);
    arma::mat ar_params_dispersion(orders_dispersion.autoregressive_orders.n_rows, orders_dispersion.autoregressive_orders.n_cols);
    arma::mat ma_params_dispersion(orders_dispersion.moving_average_orders.n_rows, orders_dispersion.moving_average_orders.n_cols);
    arma::mat cov_params_dispersion(orders_dispersion.covariate_orders.n_rows, orders_dispersion.covariate_orders.n_cols);
    Parameter::create_param_matrices(param_est_dispersion, orders_dispersion, intercept_dispersion, ar_params_dispersion, ma_params_dispersion, cov_params_dispersion);
    W_ar_dispersion->set_parameter_matrices(ar_params_dispersion);
    W_ma_dispersion->set_parameter_matrices(ma_params_dispersion);
    W_covariates_dispersion->set_parameter_matrices(cov_params_dispersion);
    const arma::vec inter_dispersion = (intercept_dispersion.n_elem == 1) ? arma::vec(ts.n_rows).fill(intercept_dispersion(0)) : intercept_dispersion;


    // Seed observation, pseudo-observation and link buffers
    arma::mat ts_extended(dim, window, arma::fill::zeros);
    if (orders_mean.n_param_ar > 0)
    {
        const auto ar_history = orders_mean.ar_time_lags.max();
        ts_extended.cols(history - ar_history, history - 1) = ts.tail_cols(ar_history);
    }
    // Dispersion histories end at the last observation, even when they start later.
    arma::mat pseudo_observations_extended(dim, window, arma::fill::zeros);
    if (orders_dispersion.n_param_ar > 0 && pseudo_observations.n_cols > 0)
    {
        const auto count = std::min(orders_dispersion.ar_time_lags.max(), pseudo_observations.n_cols);
        pseudo_observations_extended.cols(history - count, history - 1) = pseudo_observations.tail_cols(count);
    }

    arma::mat link_values_extended(dim, window, arma::fill::zeros);
    const arma::uword first_mean_link = n_history - orders_mean.max_ma_lag;
    if (orders_mean.max_ma_lag > 0 && fitted_values_mean.n_cols > first_mean_link)
    {
        const auto first = first_mean_link - covariate_time_offset;
        const auto count = fitted_values_mean.n_cols - first_mean_link;
        link_values_extended.cols(first, first + count - 1) =
            fam_mean->link(fitted_values_mean.tail_cols(count));
    }
    arma::mat dispersion_link_values_extended(dim, window, arma::fill::zeros);
    if (!negative_binomial && orders_dispersion.max_ma_lag > 0 && fitted_values_dispersion.n_cols > 0)
    {
        const auto count = std::min<arma::uword>(orders_dispersion.max_ma_lag, fitted_values_dispersion.n_cols);
        historical_dispersion_link = fam_dispersion->link(fitted_values_dispersion.tail_cols(count));
    }
    if(historical_dispersion_link.n_cols > 0)
    {
        dispersion_link_values_extended.cols(history - historical_dispersion_link.n_cols, history - 1) =
            historical_dispersion_link;
    }

    arma::mat predictions_mean(ts.n_rows, n_ahead, arma::fill::zeros);
    arma::mat predictions_dispersion(ts.n_rows, n_ahead, arma::fill::zeros);
    const unsigned int n_new_obs = copy_new_observations(ts_extended, history, new_obs_mean);

    // Advance dispersion and mean, then update both histories for the next step
    const bool sample_mean = pred_type_mean == "sample";
    for(unsigned int t = history; t < window; t++)
    {
        const unsigned int step = t - history;
        check_interrupt_periodically(step);
        const bool has_new_observation = step < n_new_obs;

        Model::calculate_link_value_at(t, dispersion_link_values_extended, pseudo_observations_extended, orders_dispersion, fam_dispersion.get(), inter_dispersion, &covariates_dispersion, W_ar_dispersion.get(), W_ma_dispersion.get(), W_covariates_dispersion.get(), false, covariate_time_offset);
        const arma::vec dispersion_link = dispersion_link_values_extended.col(t);
        const arma::vec dispersion = fam_dispersion->inverse_link(dispersion_link);
        predictions_dispersion.col(step) = (pred_type_dispersion == "link") ? dispersion_link : dispersion;

        Model::calculate_link_value_at(t, link_values_extended, ts_extended, orders_mean, fam_mean.get(), inter_mean, &covariates_mean, W_ar_mean.get(), W_ma_mean.get(), W_covariates_mean.get(), false, covariate_time_offset);
        const arma::vec mean_link = link_values_extended.col(t);
        const arma::vec conditional_mean = fam_mean->inverse_link(mean_link);
        arma::vec prediction = (pred_type_mean == "link") ? mean_link : conditional_mean;
        if(sample_mean)
        {
            if(negative_binomial) {
                // The dispersion submodel predicts E[pseudo] = 1 + phi * mu.
                arma::vec sampling_dispersion(conditional_mean.n_elem);
                for(arma::uword i = 0; i < conditional_mean.n_elem; i++) {
                    sampling_dispersion(i) = conditional_mean(i) == 0.0 || dispersion(i) <= 1.0 ?
                        0.0 : (dispersion(i) - 1.0) / conditional_mean(i);
                }
                prediction = fam_mean->sample(conditional_mean, sampling_dispersion);
            } else {
                prediction = fam_mean->sample(conditional_mean, dispersion);
            }
        }
        predictions_mean.col(step) = prediction;
        if(!has_new_observation)
        {
            ts_extended.col(t) = sample_mean ? prediction : conditional_mean;
        }

        if(has_new_observation || sample_mean)
        {
            pseudo_observations_extended.col(t) = (pseudo_obs_type == "deviance") ?
                fam_mean->deviance_residual(ts_extended.col(t), conditional_mean) :
                fam_mean->pearson_residual(ts_extended.col(t), conditional_mean);
        } else {
            pseudo_observations_extended.col(t) = dispersion;
        }
    }

    Rcpp::List result;
    result["mean"] = predictions_mean;
    result["dispersion"] = predictions_dispersion;
    return result;
}
