/*
-----------------------------------------------------------------------------
    File: dglmstarma.cpp
    Purpose: Fit the mean and dispersion components of a DGLM by alternation
    Author: Steffen Maletz
    Last modified: 2026-12-17
-----------------------------------------------------------------------------
*/

#include "glmstarma.h"
#include <optional>

// Purpose
//   Expand a time-constant dispersion estimate to a location-by-time matrix.
//
// Called by
//   - The constant-dispersion branches of dglmstarma_cpp() that use matrix-valued dispersion.
//
// Inputs and requirements
//   - coefficients contains either one shared value or one value per location.
//   - times is the length of the full observation axis.
//
// Result and effects
//   - A matrix with the same dispersion column repeated over time.
static arma::mat repeat_dispersion(const arma::vec &coefficients, arma::uword locations,
                                   arma::uword times)
{
    const arma::vec by_location = coefficients.n_elem == 1 ?
        arma::vec(locations, arma::fill::value(coefficients(0))) : coefficients;
    return arma::repmat(by_location, 1, times);
}

// Purpose
//   Convert fitted variance-to-mean ratios to the dispersion used by the count family.
//
// Called by
//   - dglmstarma_cpp() after accepting a dispersion fit and when reusing constant dispersion.
//
// Inputs and requirements
//   - links contains the mean model's link history. family maps those links to conditional means.
//   - values contains the matching fitted variance-to-mean ratios.
//
// Result and effects
//   - Updates values in place using (ratio - 1) / mean, clamped to non-negative dispersion.
static void convert_negative_binomial_dispersion(arma::mat &values, const arma::mat &links,
                                                 const Family *family)
{
    values -= 1.0;
    values /= family->inverse_link(links);
    values.clamp(0.0, arma::datum::inf);
}

// Purpose
//   Alternate mean and dispersion estimation for a double spatio-temporal GLM.
//
// Called by
//   - The public dglmstarma() wrapper after it resolves both specifications and their controls.
//
// Inputs and requirements
//   - The two normalized models share locations and may have different temporal lags.
//   - The dispersion model fits residual-based pseudo-observations from the current mean fit.
//   - A constant dispersion model can use the moment estimator when requested by control.
//
// Result and effects
//   - Returns both fitted components, their optimizer histories and joint criteria.
//   - The R wrapper adds the original call and model-specific spatial weights.
// [[Rcpp::export]]
Rcpp::List dglmstarma_cpp(const arma::mat &ts, const Rcpp::List &mean_model, const Rcpp::List &dispersion_model,
    const Rcpp::List &mean_family, const Rcpp::List &dispersion_family, const Rcpp::List &wlist,
    const Rcpp::List &mean_covariates, const Rcpp::List &dispersion_covariates,
    const Rcpp::CharacterVector &pseudo_observations, const Rcpp::Nullable<Rcpp::List> wlist_past_mean,
    const Rcpp::Nullable<Rcpp::List> wlist_covariates, const Rcpp::Nullable<Rcpp::List> wlist_ar_dispersion,
    const Rcpp::Nullable<Rcpp::List> wlist_past_mean_dispersion, const Rcpp::Nullable<Rcpp::List> wlist_covariates_dispersion,
    const Rcpp::List &control)
{
    // Model controls and initialization rules
    const bool use_sparsity = Rcpp::as<bool>(control["use_sparsity"]);
    const double sparsity_threshold = Rcpp::as<double>(control["sparsity_threshold"]);
    Rcpp::RObject init_method_param_mean = control["parameter_init"];
    Rcpp::RObject init_method_link = control["init_link"];
    Rcpp::RObject init_method_param_dispersion = control["parameter_init_dispersion"];
    Rcpp::RObject init_method_dispersion = control["init_dispersion"];

    // Alternation and backtracking controls
    const bool print_progress = Rcpp::as<bool>(control["print_progress"]);
    const bool print_warnings = Rcpp::as<bool>(control["print_warnings"]);
    const bool use_backtracking = Rcpp::as<bool>(control["use_backtracking"]);

    const double alpha_shrink = Rcpp::as<double>(control["alpha_shrink"]);
    const double alpha_start = Rcpp::as<double>(control["alpha_start"]);
    const double min_alpha = Rcpp::as<double>(control["min_alpha"]);
    // Backtracking used by the mean and optimized dispersion updates below.
    // Evaluate the old and proposed coefficients on the same window and hold the other
    // component fixed in the supplied objective. Keep the previous coefficients if needed.
    const auto backtrack = [&](const arma::vec &previous, const arma::vec &proposal,
                               const auto &log_likelihood, const char *component) -> arma::vec {
        const double baseline = log_likelihood(previous);
        for (double alpha = alpha_start; alpha >= min_alpha; alpha *= alpha_shrink) {
            const arma::vec candidate = (1.0 - alpha) * previous + alpha * proposal;
            const double likelihood = log_likelihood(candidate);
            if (std::isfinite(likelihood) && likelihood > baseline) {
                return candidate;
            }
        }
        if (print_progress && print_warnings) {
            Rcpp::warning("No improvement found in %s parameter update, reverting to previous parameters.",
                          component);
        }
        return previous;
    };

    const double convergence_threshold = control["convergence_threshold"];
    const unsigned int max_fits = control["max_fits"];
    const unsigned int history_capacity = checked_dimension_sum(max_fits, 1, "DGLM fit history length");
    const bool drop_max_mean_lag = Rcpp::as<bool>(control["drop_max_mean_lag"]);
    const bool previous_param_as_start = Rcpp::as<bool>(control["previous_param_as_start"]);
    const bool use_fast_if_const_dispersion = Rcpp::as<bool>(control["use_fast_if_const_dispersion"]);
    // Pseudo-observation choice and bounds
    const double lower_dispersion = control["lower_dispersion"];
    const double upper_dispersion = control["upper_dispersion"];
    const std::string pseudo_obs(pseudo_observations[0]);

    // Map component-specific options to the optimizer interface
    Rcpp::List control_mean = Rcpp::clone(control);
    control_mean["constrained"] = control["constrained_mean"];
    control_mean["constrain_method"] = control["constrain_method_mean"];
    Rcpp::List control_dispersion = Rcpp::clone(control);
    control_dispersion["constrained"] = control["constrained_dispersion"];
    control_dispersion["constrain_method"] = control["constrain_method_dispersion"];
    control_dispersion["parameter_init"] = init_method_param_dispersion;


    // Effective windows for the mean fit, dispersion fit and joint likelihood
    Orders mean_orders(mean_model, ts.n_rows, ts.n_cols);
    const unsigned int mean_fit_times = mean_orders.n_obs_effective;

    // The dispersion fit applies its own lags after any mean-model startup
    // columns have been removed from the pseudo-observations.
    const unsigned int dispersion_input_offset = drop_max_mean_lag ? mean_orders.max_time_lag : 0;
    const unsigned int dispersion_input_times = ts.n_cols - dispersion_input_offset;
    Orders dispersion_orders(dispersion_model, ts.n_rows, dispersion_input_times);
    const unsigned int dispersion_fit_times = dispersion_orders.n_obs_effective;

    // Mean refits, backtracking and joint likelihood comparisons use the same
    // time window after both sets of lags.
    const unsigned int joint_fit_times = ts.n_cols - mean_orders.max_time_lag - dispersion_orders.max_time_lag;
    const bool const_dispersion_model = dispersion_orders.n_param_ar == 0 &&
                                        dispersion_orders.n_param_ma == 0 &&
                                        dispersion_orders.n_param_cov == 0;
    const bool fast_dispersion_fit = const_dispersion_model && use_fast_if_const_dispersion;
    const auto mean_observations = Model::check_fit_observations(ts.n_rows, mean_fit_times,
                                                                mean_orders.n_param, "The DGLM mean model");
    if (joint_fit_times != mean_fit_times) {
        Model::check_fit_observations(ts.n_rows, joint_fit_times, mean_orders.n_param, "The DGLM mean refit");
    }
    const auto dispersion_observations = Model::check_fit_observations(ts.n_rows, dispersion_fit_times,
                                                                      dispersion_orders.n_param, "The DGLM dispersion model");
    double fast_dispersion_df = 0.0;
    if (fast_dispersion_fit) {
        const double pooled_df = Model::check_residual_degrees_of_freedom(
            mean_observations, mean_orders.n_param, "The fast DGLM dispersion fit");
        fast_dispersion_df = dispersion_orders.intercepts_equal ? pooled_df : pooled_df / ts.n_rows;
    }
    checked_matrix_elements(mean_orders.n_param, history_capacity, "Mean fit history");
    checked_matrix_elements(dispersion_orders.n_param, history_capacity, "Dispersion fit history");

    // Model data, distributions and spatial weights
    CovariateList mean_covariates_list(mean_covariates, ts.n_cols, ts.n_rows, 0, 0);
    CovariateList dispersion_covariates_list(dispersion_covariates, dispersion_input_times,
                                             ts.n_rows, 0, dispersion_input_offset);

    std::unique_ptr<Family> mean_fam(Family::create(mean_family));
    std::unique_ptr<Family> dispersion_fam(Family::create(dispersion_family));
    const bool negative_binomial = mean_fam->family_in_R == "negative_binomial";
    const bool compact_dispersion = fast_dispersion_fit && !negative_binomial;

    std::unique_ptr<Neighborhood> W_ar_mean(Neighborhood::create(wlist, sparsity_threshold, use_sparsity));
    std::unique_ptr<Neighborhood> W_ma_mean(Neighborhood::create_neighbor(mean_orders.n_param_ma, wlist_past_mean, W_ar_mean.get(), ts.n_rows, sparsity_threshold, use_sparsity));
    std::unique_ptr<Neighborhood> W_covariates_mean(Neighborhood::create_neighbor(mean_orders.n_param_cov, wlist_covariates, W_ar_mean.get(), ts.n_rows, sparsity_threshold, use_sparsity));
    std::unique_ptr<Neighborhood> W_ar_dispersion;
    std::unique_ptr<Neighborhood> W_ma_dispersion;
    std::unique_ptr<Neighborhood> W_covariates_dispersion;
    if(!const_dispersion_model)
    {
        W_ar_dispersion.reset(Neighborhood::create_neighbor(dispersion_orders.n_param_ar, wlist_ar_dispersion, W_ar_mean.get(), ts.n_rows, sparsity_threshold, use_sparsity));
        W_ma_dispersion.reset(Neighborhood::create_neighbor(dispersion_orders.n_param_ma, wlist_past_mean_dispersion, W_ar_mean.get(), ts.n_rows, sparsity_threshold, use_sparsity));
        W_covariates_dispersion.reset(Neighborhood::create_neighbor(dispersion_orders.n_param_cov, wlist_covariates_dispersion, W_ar_mean.get(), ts.n_rows, sparsity_threshold, use_sparsity));
    }
    // Initial mean state
    arma::mat link_init = Model::init_link(init_method_link, mean_orders, ts, mean_fam.get());
    arma::vec start_param_mean = Model::init_param(init_method_param_mean, mean_orders, ts, mean_fam.get());

    // Reusable buffers for the dispersion fit
    arma::mat pseudo;
    arma::mat dispersion_init;
    arma::vec start_param_dispersion;
    arma::vec dispersion_params;
    arma::vec dispersion_params_previous;
    arma::mat dispersion_vals_mat;
    arma::vec dispersion_by_location;
    const arma::vec gamma_dispersion(ts.n_rows, arma::fill::value(dispersion_fam->dispersion));
    // Evaluate the mean-model log-likelihood for `means` and their matching observations and
    // dispersion.
    const auto mean_log_likelihood = [&](const auto &means) {
        const auto observations = ts.tail_cols(means.n_cols);
        if (compact_dispersion) {
            return arma::accu(mean_fam->log_likelihood_matrix(observations, means, dispersion_by_location));
        }
        return arma::accu(mean_fam->log_likelihood_matrix(
            observations, means, dispersion_vals_mat.tail_cols(means.n_cols)));
    };
    // Install accepted dispersion before a mean refit and when finalizing a moment fit.
    // The family stores shared, location-specific or fully time-varying dispersion.
    const auto set_mean_dispersion = [&]() {
        if (compact_dispersion && dispersion_orders.intercepts_equal) {
            mean_fam->const_dispersion = true;
            mean_fam->dispersion = dispersion_params(0);
        } else {
            mean_fam->const_dispersion = false;
            if (compact_dispersion) {
                mean_fam->dispersion_matrix = dispersion_by_location;
            } else {
                mean_fam->dispersion_matrix = dispersion_vals_mat;
            }
        }
    };
    // Use site means as the initial values before forming pseudo-observations.
    arma::mat init_dispersion = arma::repmat(arma::mean(ts, 1), 1, mean_orders.max_time_lag + dispersion_orders.max_time_lag);

    // History and stopping state for the alternating fit
    unsigned int fit_counter = 0;
    bool convergence_issues = false;
    bool mean_converged = false;
    bool dispersion_converged = false;
    double change_mean = convergence_threshold + 1.0;
    double change_dispersion = convergence_threshold + 1.0;
    double change_likelihood = convergence_threshold + 1.0;
    double change_likelihood_dispersion = convergence_threshold + 1.0;
    double change_likelihood_mean = convergence_threshold + 1.0;
    arma::vec log_likelihoods_mean(history_capacity, arma::fill::zeros);
    arma::vec log_likelihoods_dispersion(history_capacity, arma::fill::zeros);
    arma::vec total_log_likelihoods(history_capacity, arma::fill::zeros);
    arma::vec fitting_times_mean(history_capacity, arma::fill::zeros);
    arma::vec fitting_times_dispersion(history_capacity, arma::fill::zeros);
    arma::uvec mean_convergence_indices(history_capacity, arma::fill::zeros);
    arma::uvec dispersion_convergence_indices(history_capacity, arma::fill::zeros);
    arma::uvec fncounts_mean(history_capacity, arma::fill::zeros);
    arma::uvec fncounts_dispersion(history_capacity, arma::fill::zeros);
    arma::uvec grcounts_mean(history_capacity, arma::fill::zeros);
    arma::uvec grcounts_dispersion(history_capacity, arma::fill::zeros);
    arma::uvec hecounts_mean(history_capacity, arma::fill::zeros);
    arma::uvec hecounts_dispersion(history_capacity, arma::fill::zeros);
    arma::ivec convergence_codes_mean(history_capacity, arma::fill::zeros);
    arma::ivec convergence_codes_dispersion(history_capacity, arma::fill::zeros);
    arma::mat params_history_mean(mean_orders.n_param, history_capacity, arma::fill::zeros);
    arma::mat params_history_dispersion(dispersion_orders.n_param, history_capacity, arma::fill::zeros);
    arma::mat start_params_mean(mean_orders.n_param, history_capacity, arma::fill::value(NA_REAL));
    arma::mat start_params_dispersion(dispersion_orders.n_param, history_capacity, arma::fill::value(NA_REAL));


    // First mean fit
    // Begin with the family's supplied dispersion. Later mean fits use the estimated dispersion.
    Design mean_design(ts, &mean_covariates_list, link_init, &mean_orders, mean_fam.get(), W_ar_mean.get(), W_ma_mean.get(), W_covariates_mean.get());
    std::optional<Design> dispersion_design;
    std::unique_ptr<FittingObject> dispersion_fitting;
    std::unique_ptr<FittingObject> mean_fitting(FittingObject::create(ts, &mean_design, &mean_orders, &mean_covariates_list, W_ma_mean.get(), mean_fam.get(), control_mean));
    arma::vec mean_params = mean_fitting->fit(start_param_mean);
    start_param_mean = mean_fitting->get_start();
    arma::vec mean_params_previous = mean_params; // For convergence check
    convergence_issues = convergence_issues || !mean_fitting->is_converged();
    mean_convergence_indices(0) = mean_fitting->is_converged() ? 1 : 0;
    params_history_mean.col(0) = mean_params;
    start_params_mean.col(0) = start_param_mean;
    fitting_times_mean(0) = mean_fitting->get_fitting_time() / 1000.0; // Convert to seconds
    fncounts_mean(0) = mean_fitting->get_fncount();
    grcounts_mean(0) = mean_fitting->get_grcount();
    hecounts_mean(0) = mean_fitting->get_hecount();
    convergence_codes_mean(0) = mean_fitting->get_convergence_code();
    mean_design.update_design(mean_params, &mean_orders, mean_fam.get(), W_ma_mean.get());
    arma::mat link_values = mean_design.link_vals;
    if(print_progress)
    {
        Rcpp::Rcout << "Mean fit 0 - Time required: " << mean_fitting->get_fitting_time() / 1000.0 << "s\n";
    }
    // The first likelihood history entry uses unit dispersion.
    log_likelihoods_mean(0) = arma::accu(mean_fam->log_likelihood(
        ts.tail_cols(mean_fit_times),
        mean_fam->inverse_link(link_values.tail_cols(mean_fit_times)),
        arma::ones(ts.n_rows, mean_fit_times)));

    arma::vec proposed_params_mean;
    arma::vec proposed_params_dispersion;
    dispersion_params_previous = arma::vec(dispersion_orders.n_param, arma::fill::zeros);
    dispersion_params = arma::vec(dispersion_orders.n_param, arma::fill::zeros);
    // Alternating estimation
    // Estimate dispersion given the current mean. Check convergence before the next mean fit.
    while(true)
    {
        Rcpp::checkUserInterrupt();
        if(!dispersion_converged)
        {
            // Construct pseudo-observations from the current mean fit
            pseudo = link_values;
            pseudo = mean_fam->inverse_link(pseudo);
            pseudo.head_cols(mean_orders.max_time_lag + dispersion_orders.max_time_lag) = init_dispersion;
            pseudo = (pseudo_obs == "deviance") ? mean_fam->deviance_residual(ts, pseudo) : mean_fam->pearson_residual(ts, pseudo);
            if(drop_max_mean_lag) {
                pseudo = pseudo.tail_cols(mean_fit_times);
            }
            pseudo.clamp(lower_dispersion, upper_dispersion); // Clamping to avoid numerical issues
            
            // Estimate dispersion by moments or optimize the Gamma model
            if(fast_dispersion_fit)
            {
                const auto pseudo_window = pseudo.tail_cols(mean_fit_times);
                dispersion_params = dispersion_orders.intercepts_equal ?
                    arma::vec(1, arma::fill::value(arma::accu(pseudo_window))) :
                    arma::vec(arma::sum(pseudo_window, 1));
                dispersion_params /= fast_dispersion_df;
                if (compact_dispersion) {
                    if (dispersion_orders.intercepts_equal) {
                        dispersion_by_location.set_size(ts.n_rows);
                        dispersion_by_location.fill(dispersion_params(0));
                    } else {
                        dispersion_by_location = dispersion_params;
                    }
                } else {
                    dispersion_vals_mat = repeat_dispersion(dispersion_params, ts.n_rows, ts.n_cols);
                }
            } else {
                dispersion_init = Model::init_link(init_method_dispersion, dispersion_orders, pseudo, dispersion_fam.get());

                if(previous_param_as_start && fit_counter > 0)
                {
                    start_param_dispersion = dispersion_params;
                } else {
                    start_param_dispersion = Model::init_param(init_method_param_dispersion, dispersion_orders, pseudo, dispersion_fam.get());
                }
                dispersion_fitting.reset();
                if (dispersion_design) {
                    dispersion_design->update_observations(pseudo, dispersion_init, dispersion_orders,
                                                           *dispersion_fam, W_ar_dispersion.get());
                } else {
                    dispersion_design.emplace(pseudo, &dispersion_covariates_list, dispersion_init,
                                              &dispersion_orders, dispersion_fam.get(), W_ar_dispersion.get(),
                                              W_ma_dispersion.get(), W_covariates_dispersion.get());
                }
                dispersion_fitting.reset(FittingObject::create(pseudo, &*dispersion_design, &dispersion_orders, &dispersion_covariates_list, W_ma_dispersion.get(), dispersion_fam.get(), control_dispersion));
                
                proposed_params_dispersion = dispersion_fitting->fit(start_param_dispersion, dispersion_fit_times);
                start_params_dispersion.col(fit_counter) = dispersion_fitting->get_start();
                
                
                convergence_issues = convergence_issues || !dispersion_fitting->is_converged();
                dispersion_convergence_indices(fit_counter) = dispersion_fitting->is_converged() ? 1 : 0;
                fncounts_dispersion(fit_counter) = dispersion_fitting->get_fncount();
                grcounts_dispersion(fit_counter) = dispersion_fitting->get_grcount();
                hecounts_dispersion(fit_counter) = dispersion_fitting->get_hecount();
                fitting_times_dispersion(fit_counter) = dispersion_fitting->get_fitting_time() / 1000.0; // Convert to seconds
                convergence_codes_dispersion(fit_counter) = dispersion_fitting->get_convergence_code();

                if (use_backtracking && fit_counter > 0) {
                    const arma::mat means = mean_fam->inverse_link(link_values.tail_cols(joint_fit_times));
                    arma::mat count_dispersion;
                    // The Gamma fit proposes dispersion coefficients. Backtracking
                    // compares the original observations' likelihood at a fixed mean.
                    const auto log_likelihood = [&](const arma::vec &parameters) {
                        Model::update_fit_links(parameters, &*dispersion_design, &dispersion_orders,
                                                W_ma_dispersion.get(), dispersion_fam.get());
                        const arma::mat pseudo_means = dispersion_fam->inverse_link(
                            dispersion_design->link_vals.tail_cols(dispersion_fit_times));
                        if (!dispersion_fam->valid_fit_expectation(pseudo_means)) {
                            return R_NegInf;
                        }
                        const auto dispersion = pseudo_means.tail_cols(joint_fit_times);
                        if (negative_binomial) {
                            // Reuse the writable buffer for the count-dispersion conversion.
                            count_dispersion = dispersion;
                            count_dispersion -= 1.0;
                            count_dispersion /= means;
                            count_dispersion.clamp(0.0, arma::datum::inf);
                            return arma::accu(mean_fam->log_likelihood_matrix(
                                ts.tail_cols(joint_fit_times), means, count_dispersion));
                        }
                        return arma::accu(mean_fam->log_likelihood_matrix(
                            ts.tail_cols(joint_fit_times), means, dispersion));
                    };
                    dispersion_params = backtrack(dispersion_params, proposed_params_dispersion,
                                                  log_likelihood, "dispersion");
                } else {
                    dispersion_params = proposed_params_dispersion;
                }
                // Update model with accepted parameters
                dispersion_design->update_design(dispersion_params, &dispersion_orders, dispersion_fam.get(), W_ma_dispersion.get());
                dispersion_vals_mat = arma::mat(ts.n_rows, ts.n_cols, arma::fill::zeros);
                
                dispersion_vals_mat.tail_cols(dispersion_design->link_vals.n_cols) = dispersion_design->link_vals;
                dispersion_vals_mat = dispersion_fam->inverse_link(dispersion_vals_mat);
                if (!dispersion_fam->valid_fit_expectation(dispersion_vals_mat.tail_cols(dispersion_fit_times))) {
                    Rcpp::stop("The fitted dispersion parameters give an invalid conditional mean.");
                }
                if(drop_max_mean_lag){
                    dispersion_vals_mat.head_cols(mean_orders.max_time_lag + dispersion_orders.max_time_lag) = init_dispersion;
                }
            }

            const arma::uword dispersion_window = fast_dispersion_fit ?
                mean_fit_times : dispersion_fit_times;
            const auto pseudo_window = pseudo.tail_cols(dispersion_window);
            log_likelihoods_dispersion(fit_counter) = compact_dispersion ?
                arma::accu(dispersion_fam->log_likelihood_matrix(pseudo_window, dispersion_by_location, gamma_dispersion)) :
                arma::accu(dispersion_fam->log_likelihood_matrix(
                    pseudo_window, dispersion_vals_mat.tail_cols(dispersion_window), gamma_dispersion));

            // The Gamma likelihood above uses the variance-to-mean ratio for
            // negative binomial data. Convert it before evaluating the mean fit.
            if (negative_binomial) {
                convert_negative_binomial_dispersion(dispersion_vals_mat, link_values, mean_fam.get());
            }
            
            if(fit_counter > 0)
            {
                change_dispersion = arma::norm(dispersion_params - dispersion_params_previous, 2) / (arma::norm(dispersion_params_previous, 2) + 1.0);
                const double current = log_likelihoods_dispersion(fit_counter);
                const double previous = log_likelihoods_dispersion(fit_counter - 1);
                change_likelihood_dispersion = (std::isfinite(current) && std::isfinite(previous)) ?
                    std::abs(current - previous) / (std::abs(previous) + 1.0) : arma::datum::inf;
            }

            if(print_progress)
            {
                if(fast_dispersion_fit)
                {
                    Rcpp::Rcout << "Dispersion fit " << fit_counter << " - Time required: NA s";
                } else {
                    Rcpp::Rcout << "Dispersion fit " << fit_counter << " - Time required: " << dispersion_fitting->get_fitting_time() / 1000.0 << "s";
                }
                (fit_counter > 0) ? Rcpp::Rcout << ", rel. change in parameters: " << change_dispersion << ", rel. change in ll: " << change_likelihood_dispersion << "\n" : Rcpp::Rcout << "\n";
            }
            dispersion_params_previous = dispersion_params;
            dispersion_converged = (change_dispersion < convergence_threshold) || (change_likelihood_dispersion < convergence_threshold);
        } else {
            if (fast_dispersion_fit && negative_binomial) {
                dispersion_vals_mat = repeat_dispersion(dispersion_params, ts.n_rows, ts.n_cols);
                convert_negative_binomial_dispersion(dispersion_vals_mat, link_values, mean_fam.get());
            }
            log_likelihoods_dispersion(fit_counter) = log_likelihoods_dispersion(fit_counter - 1);
            dispersion_convergence_indices(fit_counter) = dispersion_convergence_indices(fit_counter - 1);
            convergence_codes_dispersion(fit_counter) = convergence_codes_dispersion(fit_counter - 1);
        }
        if (fast_dispersion_fit) {
            dispersion_convergence_indices(fit_counter) = 1;
        }
        params_history_dispersion.col(fit_counter) = dispersion_params;
        total_log_likelihoods(fit_counter) = mean_log_likelihood(
            mean_fam->inverse_link(link_values.tail_cols(joint_fit_times)));
        if (fit_counter > 0) {
            const double previous_likelihood = total_log_likelihoods(fit_counter - 1);
            change_likelihood = std::abs(total_log_likelihoods(fit_counter) - previous_likelihood) /
                (std::abs(previous_likelihood) + 1.0);
        }

        // Check for convergence before starting another mean fit.
        if ((mean_converged && dispersion_converged) || fit_counter >= max_fits ||
            change_likelihood < convergence_threshold)
        {
            break;
        }

        ++fit_counter;
        Rcpp::checkUserInterrupt();
        // Refit the mean on the joint window with the accepted dispersion
        if(!mean_converged)
        {
            set_mean_dispersion();
            const arma::vec &optimizer_start = previous_param_as_start ? mean_params : start_param_mean;
            proposed_params_mean = mean_fitting->fit(optimizer_start, joint_fit_times);
            start_params_mean.col(fit_counter) = mean_fitting->get_start();

            convergence_issues = convergence_issues || !mean_fitting->is_converged();
            mean_convergence_indices(fit_counter) = mean_fitting->is_converged() ? 1 : 0;
            fncounts_mean(fit_counter) = mean_fitting->get_fncount();
            grcounts_mean(fit_counter) = mean_fitting->get_grcount();
            hecounts_mean(fit_counter) = mean_fitting->get_hecount();
            fitting_times_mean(fit_counter) = mean_fitting->get_fitting_time() / 1000.0; // Convert to seconds
            convergence_codes_mean(fit_counter) = mean_fitting->get_convergence_code();

            if (use_backtracking) {
                // Evaluate the backtracking objective for candidate mean `parameters`.
                const auto log_likelihood = [&](const arma::vec &parameters) {
                    Model::update_fit_links(parameters, &mean_design, &mean_orders, W_ma_mean.get(), mean_fam.get());
                    const arma::mat means = mean_fam->inverse_link(
                        mean_design.link_vals.tail_cols(mean_fit_times));
                    if (!mean_fam->valid_fit_expectation(means)) {
                        return R_NegInf;
                    }
                    return mean_log_likelihood(means.tail_cols(joint_fit_times));
                };
                mean_params = backtrack(mean_params, proposed_params_mean, log_likelihood, "mean");
            } else {
                mean_params = proposed_params_mean;
            }

            params_history_mean.col(fit_counter) = mean_params;
            mean_design.update_design(mean_params, &mean_orders, mean_fam.get(), W_ma_mean.get());
            link_values = mean_design.link_vals;
            change_mean = arma::norm(mean_params - mean_params_previous, 2) / (arma::norm(mean_params_previous, 2) + 1.0);
            log_likelihoods_mean(fit_counter) = mean_log_likelihood(
                mean_fam->inverse_link(link_values.tail_cols(mean_fit_times)));
            change_likelihood_mean = std::abs(log_likelihoods_mean(fit_counter) - log_likelihoods_mean(fit_counter - 1)) / (std::abs(log_likelihoods_mean(fit_counter - 1)) + 1.0);
            if(print_progress)
            {
                Rcpp::Rcout << "Mean fit " << fit_counter << " - Time required: " << mean_fitting->get_fitting_time() / 1000.0 << "s";
                (fit_counter > 0) ? Rcpp::Rcout << ", rel. change in parameters: " << change_mean << ", rel. change in ll: " << change_likelihood_mean << "\n" : Rcpp::Rcout << "\n";
            }
            mean_params_previous = mean_params;
            mean_converged = (change_mean < convergence_threshold) || (change_likelihood_mean < convergence_threshold);
        } else {
            params_history_mean.col(fit_counter) = mean_params;
            log_likelihoods_mean(fit_counter) = log_likelihoods_mean(fit_counter - 1);
            mean_convergence_indices(fit_counter) = mean_convergence_indices(fit_counter - 1);
            convergence_codes_mean(fit_counter) = convergence_codes_mean(fit_counter - 1);
        }
    }

    if(convergence_issues && print_warnings)
    {
        Rcpp::warning("There were convergence issues in at least one of the model fits (mean or dispersion). Please check the results carefully and consider increasing 'maxit' or different model orders.");
    }
    if(change_likelihood > convergence_threshold && !(mean_converged && dispersion_converged) && print_warnings)
    {
        Rcpp::warning("Model did not converge after " + std::to_string(fit_counter) + " iterations. Use results with care and consider increasing the maximum number of iterations ('max_fits') or a different model specification.");
    }

    // Report convergence histories and optimizer metadata
    Rcpp::List algorithm_info;
    algorithm_info["mean"] = mean_fitting->get_algorithm_info();
    if(fast_dispersion_fit)
    {
        algorithm_info["dispersion"] = Rcpp::List::create(
            Rcpp::Named("method") = "moment estimator", 
            Rcpp::Named("algorithm") = "none"
        );
    } else {
        algorithm_info["dispersion"] = dispersion_fitting->get_algorithm_info();
    }
    const unsigned int history_length = fit_counter + 1;
    Rcpp::List convergence_info;
    convergence_info["start"] = Rcpp::List::create(
        Rcpp::Named("mean") = start_params_mean.head_cols(history_length),
        Rcpp::Named("dispersion") = start_params_dispersion.head_cols(history_length)
    );
    convergence_info["fncount"] = Rcpp::List::create(
        Rcpp::Named("mean") = fncounts_mean.head(history_length),
        Rcpp::Named("dispersion") = fncounts_dispersion.head(history_length)
    );
    convergence_info["grcount"] = Rcpp::List::create(
        Rcpp::Named("mean") = grcounts_mean.head(history_length),
        Rcpp::Named("dispersion") = grcounts_dispersion.head(history_length)
    );
    convergence_info["hecount"] = Rcpp::List::create(
        Rcpp::Named("mean") = hecounts_mean.head(history_length),
        Rcpp::Named("dispersion") = hecounts_dispersion.head(history_length)
    );
    convergence_info["fitting_time"] = Rcpp::List::create(
        Rcpp::Named("mean") = fitting_times_mean.head(history_length),
        Rcpp::Named("dispersion") = fitting_times_dispersion.head(history_length)
    );
    convergence_info["convergence"] = Rcpp::List::create(
        Rcpp::Named("mean") = mean_convergence_indices.head(history_length),
        Rcpp::Named("dispersion") = dispersion_convergence_indices.head(history_length)
    );
    convergence_info["convergence_codes"] = Rcpp::List::create(
        Rcpp::Named("mean") = convergence_codes_mean.head(history_length),
        Rcpp::Named("dispersion") = convergence_codes_dispersion.head(history_length)
    );
    convergence_info["outer_iterations"] = fit_counter;
    
    // Coefficients and diagnostics at the accepted fits
    Parameter mean_parameters(mean_params, mean_orders);
    Rcpp::List param_est_mean = mean_parameters.return_param_list();
    Rcpp::List param_est_dispersion;
    if(const_dispersion_model)
    {
        param_est_dispersion = Rcpp::List::create(
            Rcpp::Named("intercept") = dispersion_params
        );
    } else {
        Parameter dispersion_parameters(dispersion_params, dispersion_orders);
        param_est_dispersion = dispersion_parameters.return_param_list();
    }

    arma::mat fitted_values_mean = mean_fam->inverse_link(arma::reshape(link_values, ts.n_rows, link_values.n_elem / ts.n_rows));
    total_log_likelihoods(fit_counter) = mean_log_likelihood(fitted_values_mean.tail_cols(joint_fit_times));

    if (fast_dispersion_fit) {
        set_mean_dispersion();
    }

    Rcpp::List results_mean;
    // Reserve the first slot and copy the observations after computing the diagnostics.
    results_mean["ts"] = R_NilValue;
    results_mean["covariates"] = mean_covariates;
    results_mean["model"] = mean_model;
    results_mean["family"] = mean_family;
    results_mean["coefficients_list"] = param_est_mean;
    results_mean["coefficients"] = mean_params;
    results_mean["n_obs_effective"] = mean_fit_times;
    results_mean["max_time_lag"] = mean_orders.max_time_lag;
    double qic_total = Model::append_fit_diagnostics(
        results_mean, mean_params, arma::vectorise(ts.tail_cols(mean_fit_times)), mean_design,
        mean_orders, W_ma_mean.get(), *mean_fam, mean_observations, ts.n_cols, "DGLM mean model");
    results_mean["ts"] = ts;
    results_mean["fitted.values"] = fitted_values_mean;
    results_mean["link_values"] = mean_design.link_vals;
    results_mean["param_history"] = params_history_mean.head_cols(history_length);
    results_mean["log_likelihood_history"] = log_likelihoods_mean.head(history_length);


    Rcpp::List results_dispersion;
    results_dispersion["ts"] = pseudo;
    results_dispersion["pseudo_type"] = pseudo_obs;
    results_dispersion["covariates"] = dispersion_covariates;
    results_dispersion["model"] = dispersion_model;
    results_dispersion["family"] = dispersion_family;
    results_dispersion["coefficients_list"] = param_est_dispersion;
    results_dispersion["coefficients"] = dispersion_params;
    results_dispersion["n_obs_effective"] = fast_dispersion_fit ?
        mean_fit_times : dispersion_fit_times;
    results_dispersion["max_time_lag"] = dispersion_orders.max_time_lag;

    if(!fast_dispersion_fit)
    {
        qic_total += Model::append_fit_diagnostics(
            results_dispersion, dispersion_params, arma::vectorise(pseudo.tail_cols(dispersion_fit_times)),
            *dispersion_design, dispersion_orders, W_ma_dispersion.get(), *dispersion_fam,
            dispersion_observations, ts.n_cols, "DGLM dispersion model");
        results_dispersion["link_values"] = dispersion_design->link_vals;
    }
    arma::mat fitted_values_dispersion;
    if (compact_dispersion) {
        fitted_values_dispersion = arma::repmat(dispersion_by_location, 1, pseudo.n_cols);
    } else if (fast_dispersion_fit) {
        fitted_values_dispersion = dispersion_vals_mat.tail_cols(pseudo.n_cols);
    } else {
        fitted_values_dispersion = std::move(dispersion_vals_mat);
    }
    results_dispersion["fitted.values"] = fitted_values_dispersion;
    results_dispersion["dispersion_matrix"] = fitted_values_dispersion;
    results_dispersion["param_history"] = params_history_dispersion.head_cols(history_length);
    results_dispersion["log_likelihood_history"] = log_likelihoods_dispersion.head(history_length);

    // Joint criteria on the original series scale
    double total_ll = total_log_likelihoods(fit_counter);
    total_ll /= joint_fit_times;
    total_ll *= ts.n_cols;
    double aic_total = -2.0 * total_ll + 2.0 * (dispersion_orders.n_param + mean_orders.n_param);
    double bic_total = -2.0 * total_ll + std::log(static_cast<double>(joint_fit_times) * ts.n_rows) * (dispersion_orders.n_param + mean_orders.n_param);
    qic_total += -2.0 * total_ll;
    if(fast_dispersion_fit)
    {
        qic_total += 2.0 * dispersion_orders.n_param;
    } 

    Rcpp::List results;
    results["mean"] = results_mean;
    results["dispersion"] = results_dispersion;
    results["target_dim"] = ts.n_rows;
    results["algorithm_info"] = algorithm_info;
    results["convergence_info"] = convergence_info;
    results["total_log_likelihood_history"] = total_log_likelihoods.head(history_length);
    results["total_log_likelihood"] = total_ll;
    results["aic"] = aic_total;
    results["bic"] = bic_total;
    results["qic"] = qic_total;
    return results;
}
