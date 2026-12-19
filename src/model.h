/*
-----------------------------------------------------------------------------
    File: model.h
    Purpose: Declare operations shared by fitting, simulation and forecasting
    Author: Steffen Maletz
    Last modified: 2026-12-17
-----------------------------------------------------------------------------
*/

#ifndef MODEL_H
#define MODEL_H

class Model
{
    public:
    // Starting values and effective windows in model_initialization.cpp
    static arma::mat init_link(const Rcpp::RObject &method, const Orders &orders, const arma::mat &ts, const Family* fam);
    static arma::vec init_param(const Rcpp::RObject &method, const Orders &orders, const arma::mat &ts, const Family* fam);
    static arma::uword check_fit_observations(arma::uword locations, unsigned int times,
                                             unsigned int coefficients, const char *model_part);
    static double check_residual_degrees_of_freedom(arma::uword observations, unsigned int coefficients,
                                                    const char *model_part);

    // Evaluation at fitted coefficients in model.cpp
    static arma::vec update_fit_links(const arma::vec &x, Design *design, const Orders *orders, Neighborhood *W_ma, const Family *family);
    static double log_likelihood(const arma::vec &x, arma::vec &score, arma::mat &information, const arma::vec &ts_vec, Design * design, const Orders * orders, Neighborhood * W_ma, const Family * family, bool calc_score, bool calc_information, const unsigned int &n_obs);

    // Fit output in fit_diagnostics.cpp
    static arma::mat variance_estimation(const arma::vec &ts_vec, const Design &design,
                                         const Family *family, const arma::mat &information,
                                         const Orders *orders, const char *model_part);
    static double append_fit_diagnostics(Rcpp::List &result, const arma::vec &coefficients,
                                         const arma::vec &ts_vec, Design &design, const Orders &orders,
                                         Neighborhood *W_ma, const Family &family, arma::uword observations,
                                         arma::uword original_times, const char *model_part);

    // Forecast and simulation recursion in model.cpp
    static void calculate_link_value_at(unsigned int t, arma::mat &link_values, const arma::mat &ts, const Orders &model_orders, const Family * fam, const arma::vec &intercept, const CovariateList * covariates, const Neighborhood * W_ar, const Neighborhood * W_ma, const Neighborhood * W_covariates, const bool &ignore_covariates, unsigned int covariate_time_offset = 0);
};

#endif
