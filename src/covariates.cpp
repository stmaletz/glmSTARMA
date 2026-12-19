/*
-----------------------------------------------------------------------------
    File: covariates.cpp
    Purpose: Align native covariate histories and build covariate design columns
    Author: Steffen Maletz
    Last modified: 2026-12-17
-----------------------------------------------------------------------------
*/

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp17)]]
#include "glmstarma.h"
using namespace Rcpp;

// Purpose
//   Convert each R covariate into its native time and location representation.
//
// Called by
//   - The native fitting, simulation and prediction entry points.
//
// Inputs and requirements
//   - n_obs and dim are the required time and location counts.
//   - burn_in shifts the time axis for simulation. time_offset selects a later input window.
//
// Result and effects
//   - Stores the covariates with their names and whether each one varies over time.
CovariateList::CovariateList(const Rcpp::List &covariates, const unsigned int &n_obs, const unsigned int &dim, const int &burn_in, const unsigned int &time_offset) : n_obs(n_obs), dim(dim), burn_in(burn_in)
{
    n_covariates = covariates.size();
    if(n_covariates > 0)
    {
        list_of_covariates.reserve(n_covariates);
        const arma::uword required_obs = static_cast<arma::uword>(time_offset) + n_obs;
        Rcpp::CharacterVector covariate_names_cv = covariates.names();
        covariate_names = Rcpp::as<std::vector<std::string>>(covariate_names_cv);
        /*
        if(covariate_names.size() == 0){
            covariate_names.resize(n_covariates);
            for(unsigned int i = 0; i < n_covariates; i++){
                covariate_names[i] = "X" + std::to_string(i + 1);
            }
        }
        */
        arma::vec temp(n_covariates); // For finding time-constant covariates
        for(unsigned int i = 0; i < n_covariates; i++){
            Rcpp::RObject cov_temp = covariates[i];
            if(cov_temp.hasAttribute("const")){
                Rcpp::CharacterVector attribute = cov_temp.attr("const");
                if(attribute[0] == "time"){
                    Rcpp::NumericVector values = Rcpp::as<Rcpp::NumericVector>( cov_temp );
                    arma::vec arma_vals = Rcpp::as<arma::vec>( values );
                    list_of_covariates.push_back(std::make_unique<TimeConstantCovariate>(std::move(arma_vals), burn_in));
                    temp(i) = 1;
                } else if(attribute[0] == "space"){
                    Rcpp::NumericVector values = Rcpp::as<Rcpp::NumericVector>( cov_temp );
                    arma::vec arma_vals = Rcpp::as<arma::vec>( values );
                    if(arma_vals.n_elem < required_obs) {
                        Rcpp::warning("At least one covariate has fewer number of observations in time than needed. Last value will be repeated to match the number of observations.");
                        arma::vec extended_vals(required_obs, arma::fill::zeros);
                        extended_vals.head(arma_vals.n_elem) = arma_vals;
                        extended_vals.tail(required_obs - arma_vals.n_elem).fill(arma_vals(arma_vals.n_elem - 1));
                        arma_vals = extended_vals;
                    }
                    if(n_obs > 0) {
                        arma_vals = arma_vals.subvec(time_offset, required_obs - 1);
                    } else {
                        arma_vals = arma_vals.head(0);
                    }
                    list_of_covariates.push_back(std::make_unique<SpatialConstantCovariate>(std::move(arma_vals), dim, burn_in));
                }
            // Buffer
            } else {
                Rcpp::NumericMatrix values = covariates[i];
                arma::mat arma_vals = Rcpp::as<arma::mat>( values );
                if(arma_vals.n_cols < required_obs) {
                    Rcpp::warning("At least one covariate has fewer number of observations in time than needed. Last value will be repeated to match the number of observations.");
                    arma::mat extended_vals(dim, required_obs, arma::fill::zeros);
                    extended_vals.head_cols(arma_vals.n_cols) = arma_vals;
                    extended_vals.tail_cols(required_obs - arma_vals.n_cols) = arma::repmat(arma_vals.col(arma_vals.n_cols - 1), 1, required_obs - arma_vals.n_cols);
                    arma_vals = extended_vals;
                }
                if(n_obs > 0) {
                    arma_vals = arma_vals.cols(time_offset, required_obs - 1);
                } else {
                    arma_vals = arma_vals.head_cols(0);
                }
                list_of_covariates.push_back(std::make_unique<DefaultCovariate>(std::move(arma_vals), burn_in));
            }
        }
        time_variant_covariates = arma::find(temp == 0);
    }
}


// Next two functions are for future extensions of the package, not implemented yet.

/*
    Constructor to create empty CovariateList

    Parameters:
    * n_obs: Number of time points (calculated automatically from data)
    * dim: Dimension of the multivariate time series (calculated automatically from data)

    Details:
    This constructor initializes an empty CovariateList with specified number of observations and dimensions.
*/
/*
CovariateList::CovariateList(const unsigned int &n_obs, const unsigned int &dim) : n_obs(n_obs), dim(dim), burn_in(0), n_covariates(0)
{
    time_variant_covariates = arma::uvec();
}
*/

/*
    Function to add a single Covariate to the CovariateList

    Parameters:
    * cov: Owning pointer to the Covariate object to add

    Details:
    This function appends the provided Covariate object to the list of covariates and updates the count of covariates.
*/
/*
void CovariateList::add_covariate(std::unique_ptr<Covariate> cov)
{
    const bool is_time_constant = cov->is_time_constant;
    list_of_covariates.push_back(std::move(cov));
    n_covariates++;
    if(is_time_constant){
        time_variant_covariates.resize(n_covariates);
        time_variant_covariates(n_covariates - 1) = 1;
    }
}
*/



// Purpose
//   Retrieve one covariate across locations at a given time.
// Called by
//   - Model::calculate_link_value_at() for a simulation or forecast step.
// Result
//   - A vector in location order. The covariate representation handles its time indexing.
arma::vec CovariateList::get_values_at(const int &k, const int &t) const {
    return (list_of_covariates.at(k))->get_values_at(t);
}


// Next function are for future extensions of the package, not implemented yet.

/*
    Function to delete the last 'to_delete' covariates from the CovariateList
*/
/*
void CovariateList::delete_last_covariates(unsigned int &to_delete) {
    for (unsigned int i = 0; i < to_delete; i++) {
        list_of_covariates.pop_back();
    }
    n_covariates -= to_delete;
    time_variant_covariates = time_variant_covariates.head(n_covariates);
}
*/

// Purpose
//   Populate the fixed covariate block for the effective fit window.
// Called by
//   - The Design constructor for GLM and DGLM fitting.
// Inputs and requirements
//   - orders selects active spatial orders and weights supplies their matrices.
// Result and effects
//   - Writes to the supplied design view in covariate and spatial order.
void CovariateList::fill_design_matrix(arma::subview<double> destination, const arma::umat &orders,
                                       const Neighborhood &weights) const
{
    const arma::uword first_time = n_obs - destination.n_rows / dim;
    arma::uword col_index = 0;

    for(unsigned int k = 0; k < n_covariates; k++)
    {
        arma::uvec orders_lag = arma::find( orders.col(k) );
        for(unsigned int o : orders_lag)
        {
            const auto &covariate = *list_of_covariates[k];
            arma::vec constant_values;
            if (covariate.is_time_constant && burn_in < static_cast<int>(n_obs)) {
                constant_values = weights.multiply_with_x(o, covariate.values);
            }
            auto column = destination.col(col_index++);
            for (arma::uword t = first_time; t < n_obs; ++t)
            {
                const arma::uword step = t - first_time;
                check_interrupt_periodically(step);
                const arma::uword first_row = step * dim;
                auto rows = column.rows(first_row, first_row + dim - 1);
                if (!constant_values.is_empty() && static_cast<int>(t) >= burn_in) {
                    rows = constant_values;
                } else {
                    rows = weights.multiply_with_x(o, get_values_at(k, t));
                }
            }
        }
    }
}


// Next function is for future extensions of the package, not implemented yet.

/*
    Function to create a design matrix from some covariates in the CovariateList according to the model orders

    Parameters:
    * covariate_indices: Indices of the covariates to be included in the design matrix
    * orders: Orders of the covariates as matrix. Same number of columns as the length of covariate_indices
    * W_covariates: Pointer to Neighborhood object containing the spatial weights for covariates
*/
/*
arma::mat CovariateList::create_design_matrix(const arma::uvec &covariate_indices, const arma::umat &orders, Neighborhood * W_covariates) const
{
    const arma::uword n_params = arma::accu(orders);
    const arma::uword design_rows = checked_matrix_elements(n_obs, dim, "Covariate design row count");
    checked_matrix_elements(design_rows, n_params, "Covariate design matrix");
    arma::mat design_matrix(design_rows, n_params);
    unsigned int col_index = 0;

    unsigned int start_row = 0;
    unsigned int end_row = 0;
    arma::vec cov_values;

    for(unsigned int k = 0; k < covariate_indices.n_elem; k++)
    {
        arma::uvec orders_lag = arma::find( orders.col(k) );
        for(unsigned int o : orders_lag)
        {
            for(unsigned int t = 0; t < n_obs; t++)
            {
                check_interrupt_periodically(t);
                start_row = t * dim;
                end_row = (t + 1) * dim - 1;
                cov_values = get_values_at(covariate_indices(k), t);
                design_matrix.submat(start_row, col_index, end_row, col_index) = W_covariates->multiply_with_x(o, cov_values);
            }
            col_index++;
        }
    }
    return design_matrix;
}
*/





