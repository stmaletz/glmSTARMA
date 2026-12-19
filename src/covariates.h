/*
-----------------------------------------------------------------------------
    File: covariates.h
    Purpose: Declare the native covariate representations and their collection
    Author: Steffen Maletz
    Last modified: 2026-12-19
-----------------------------------------------------------------------------
*/

#ifndef COVARIATES_H
#define COVARIATES_H

/*
    Abstract base class for different types of covariates
*/
class Covariate{
    protected:
    int burn_in;

    public:
    bool is_time_constant;
    arma::mat values;
    // Construct an empty covariate.
    /*
    Covariate() {};
    */
    // Set the burn-in length and indicate whether the covariate varies over time.
    /*
    Covariate(int burn_in, bool is_time_constant) {
        this->burn_in = burn_in;
        this->is_time_constant = is_time_constant;
    };
    */
    // Store `covariate_values` with a `burn_in` length and a time-constant flag.
    Covariate(arma::mat covariate_values, int burn_in, bool is_time_constant)
        : burn_in(burn_in), is_time_constant(is_time_constant), values(std::move(covariate_values)) {}
    // Destroy the Covariate object.
    virtual ~Covariate() = default;
    // Return the covariate values at time `t` by location.
    virtual arma::vec get_values_at(int t) = 0;
    // Append new time points from `vals`.
    virtual void append_values(arma::mat vals) = 0;
    // Remove the most recent `to_delete` time points.
    /*
    virtual void delete_last_values(int to_delete) = 0;
    */
};

/*
    Class for time-constant covariates, i.e. covariates that do not change over time but only over space
    Only the values at each location are stored
*/
class TimeConstantCovariate : public Covariate {
    public:
    // Store one value per location in `covariate_values`, active from `burn_in`.
    TimeConstantCovariate(arma::mat covariate_values, int burn_in) : Covariate(std::move(covariate_values), burn_in, true) {};
    // Destroy the TimeConstantCovariate object.
    ~TimeConstantCovariate() = default;
    // Return the fixed values by location, or zeros when `t` precedes burn-in.
    arma::vec get_values_at(int t){
        if(t >= burn_in){
            return values.col(0);
        } else {
            return arma::zeros(values.n_rows);
        }
    }
    // Ignore `vals` because a time-constant covariate has no time series to extend.
    void append_values(arma::mat vals){};
    // Ignore `to_delete` because the covariate stores only time-constant values.
    /*
    void delete_last_values(int to_delete){};
    */
};

/*
    Class for spatial-constant covariates, i.e. covariates that do not change over space but only over time
    Only the values at each time point are stored
*/
class SpatialConstantCovariate : public Covariate {
    private:
    arma::vec returned_value;
    public:
    // Store one value per time point in `covariate_values` for all `dim` locations.
    // `burn_in` is the number of initial time points with zero exposure.
    SpatialConstantCovariate(arma::mat covariate_values, int dim, int burn_in)
        : Covariate(std::move(covariate_values), burn_in, false), returned_value(dim, arma::fill::zeros) {}
    // Destroy the SpatialConstantCovariate object.
    ~SpatialConstantCovariate() = default;
    // Repeat the value at time `t` across locations. Use zeros before burn-in and the last value
    // beyond the series.
    arma::vec get_values_at(int t){
        if(t >= burn_in){
            const auto time_index = static_cast<arma::uword>(t - burn_in);
            if(time_index >= values.n_elem){
                returned_value.fill(values(values.n_elem - 1));
            } else {
                returned_value.fill(values(time_index));
            }
        } else {
            returned_value.zeros();
        }
        return returned_value;
    }
    // Append `vals` as additional time points in the shared series.
    void append_values(arma::mat vals){
        values = arma::join_cols(values, vals);
    }
    // Remove the last `to_delete` time points from the shared series.
    /*
    void delete_last_values(int to_delete){
        values = values.head_rows(values.n_elem - to_delete);
    }
    */
};

/*
    Class for default covariates, i.e. covariates that change over both space and time
    These are submitted as a matrix with same dimensions as the time series that is modeled or simulated
*/
class DefaultCovariate : public Covariate {
    public:
    // Store `covariate_values` by location and time, with data starting at `burn_in`.
    DefaultCovariate(arma::mat covariate_values, int burn_in) : Covariate(std::move(covariate_values), burn_in, false) {};
    // Destroy the DefaultCovariate object.
    ~DefaultCovariate() = default;
    // Return the location values at time `t`. Use zeros before burn-in and the last column beyond
    // the series.
    arma::vec get_values_at(int t){
        if(t >= burn_in){
            const auto time_index = static_cast<arma::uword>(t - burn_in);
            if(time_index >= values.n_cols){
                return values.col(values.n_cols - 1);
            } else {
                return values.col(time_index);
            }
        } else {
            return arma::zeros(values.n_rows);
        }
    }
    // Append `vals` as time columns with the same location rows.
    void append_values(arma::mat vals){
        values = arma::join_rows(values, vals);
    }
    // Remove the last `to_delete` time columns.
    /*
    void delete_last_values(int to_delete){
        values = values.head_cols(values.n_cols - to_delete);
    }
    */
};

// End of Covariate Classes

/*
    Class to manage a list of covariates
*/
class CovariateList {
    private:
    unsigned int n_obs;
    const unsigned int dim;
    arma::uvec time_variant_covariates;
    const int burn_in;
    public:
    std::vector<std::unique_ptr<Covariate>> list_of_covariates;
    unsigned int n_covariates;
    std::vector<std::string> covariate_names;
    CovariateList(const Rcpp::List &covariates, const unsigned int &n_obs, const unsigned int &dim, const int &burn_in, const unsigned int &time_offset);
    /*
    CovariateList(const unsigned int &n_obs, const unsigned int &dim);
    */
    arma::vec get_values_at(const int &k, const int &t) const;
    // Report whether any covariate varies over time.
    bool has_time_variant_covariates() const {
        return !time_variant_covariates.is_empty();
    }
    // Function to append additional covariate values for prediction
    // Match covariates in `other` by name and append their values to the time-varying covariates.
    void append_covariate_values(const CovariateList &other)
    {
        for(arma::uword i : time_variant_covariates)
        {
            auto it = std::find(other.covariate_names.begin(), other.covariate_names.end(), covariate_names[i]);
            if(it == other.covariate_names.end())
            {
                Rcpp::warning("Covariate " + covariate_names[i] + " was not found in the new covariate values.");
            } else {
                auto index = std::distance(other.covariate_names.begin(), it);
                list_of_covariates[i]->append_values(other.list_of_covariates[index]->values);
            }
        }
        n_obs += other.n_obs;
    }
    /*
    void delete_last_covariates(unsigned int &to_delete);
    */
    /*
    void add_covariate(std::unique_ptr<Covariate> cov);
    */
    void fill_design_matrix(arma::subview<double> destination, const arma::umat &orders,
                            const Neighborhood &weights) const;
    /*
    arma::mat create_design_matrix(const arma::uvec &covariate_indices, const arma::umat &orders, Neighborhood * W_covariates) const;
    */
};


#endif
