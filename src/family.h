/*
-----------------------------------------------------------------------------
    File: family.h
    Purpose: Declare the common family interface used by fitting, simulation and prediction
    Author: Steffen Maletz
    Last modified: 2026-12-17
-----------------------------------------------------------------------------
*/

// Concrete distribution classes are declared in family_distributions.h.

#ifndef FAMILY_H
#define FAMILY_H

// Call paths
//   - Model evaluates likelihoods, links and variance through the public matrix methods.
//   - Design uses observation and feedback transformations to build the model recursion.
//   - Forecast and simulation routines call sample() for random draws.
//
// Shape conventions
//   - Matrix rows are locations. When time points are stacked, locations remain contiguous.
//   - Dispersion can be shared, location-specific or a matrix by location and time.
//   - Distribution classes provide the scalar calculations and sampling implementations.
class Family
{
protected:
    Rcpp::S4 copula_object;
    bool use_dependence = false;
    Rcpp::Function copula_sample = Rcpp::Environment::namespace_env("copula")["rCopula"];
    virtual const arma::vec random_observation_independent(const arma::vec &expectation) const = 0;
    virtual const arma::vec random_observation(const arma::vec &expectation) const = 0;
    virtual const arma::vec random_observation_independent(const arma::vec &expectation, const arma::vec &dispersion_) const = 0;
    virtual const arma::vec random_observation(const arma::vec &expectation, const arma::vec &dispersion_) const = 0;
    // The row identifies the location, or the row in a column-stacked time series.
    virtual const double inverse_link(const double x, arma::uword) const = 0;
    virtual const double link(const double x, arma::uword) const = 0;
    // The default feedback transformation is the identity.
    virtual const double derivative_link_trafo(double, arma::uword) const { return 1.0; }
    virtual const double derivative_inverse_link(const double x, arma::uword) const = 0;
    virtual const double observation_trafo(const double x, arma::uword) const = 0;
    virtual const double link_trafo(double x, arma::uword) const { return x; }
    virtual const double log_likelihood(const double &observation, const double &expectation, const double &dispersion_, arma::uword) const = 0;
    virtual const double deviance_residual(const double &observation, const double &expectation, arma::uword) const = 0;
    virtual const double pearson_residual(const double &observation, const double &expectation, arma::uword) const = 0;
public:
    double dispersion;
    arma::mat dispersion_matrix;
    bool const_dispersion;

    const bool identity_link_trafo;
    const bool only_positive_parameters;
    const std::string family_in_R; // Name of Family in R
    const std::string link_name; // Link-Name for R

    // Configure the GLM family.
    // Dispersion may be shared or vary by location or time.
    // `identity_link_trafo` flags unchanged feedback links, and `only_positive` restricts
    // coefficients to nonnegative values.
    // The name arguments identify the distribution and link in R.
    // `copula_obj` optionally supplies dependence across locations.
    Family(Rcpp::RObject dispersion_, const bool identity_link_trafo, const bool &only_positive, const Rcpp::Nullable<Rcpp::S4> &copula_obj, const char* family_name, const char* link_name_r)  : identity_link_trafo(identity_link_trafo), only_positive_parameters(only_positive), family_in_R(family_name), link_name(link_name_r)
    {
        if(copula_obj.isNotNull())
        {
            this->use_dependence = true;
            this->copula_object = Rcpp::S4( copula_obj );
        }

        // If dispersion_ is a numeric vector of length 1, then constant, otherwise matrix
        if(Rf_isMatrix(dispersion_))
        {
            const_dispersion = false;
            Rcpp::NumericMatrix disp_mat(dispersion_);
            dispersion_matrix = Rcpp::as<arma::mat>(disp_mat);
        } else
        {
            Rcpp::NumericVector disp_vec(dispersion_);
            const_dispersion = disp_vec.size() == 1;
            if(const_dispersion)
            {
              dispersion = disp_vec[0];
            } else {
              dispersion_matrix = arma::mat(disp_vec.size(), 1);
              dispersion_matrix.col(0) = Rcpp::as<arma::vec>(disp_vec);
            }
        }
    };
    // Destroy the Family object.
    virtual ~Family() = default;
    
    static Family * create(const Rcpp::List &family,
                           const Rcpp::Nullable<Rcpp::S4> &copula_obj = R_NilValue);

    // Apply the inverse link elementwise to the link values in `x`.
    const arma::mat inverse_link(const arma::mat &x) const
    {
        arma::mat result(x.n_rows, x.n_cols);
        for(unsigned int i = 0; i < x.n_rows; i++)
        {
            for(unsigned int j = 0; j < x.n_cols; j++)
            {
                check_interrupt_periodically(i * x.n_cols + j);
                result(i, j) = this->inverse_link( (double) x(i, j), i);
            }
        }
        return result;
    };
    // Apply the link elementwise to the response means in `x`.
    const arma::mat link(const arma::mat &x) const
    {
        arma::mat result(x.n_rows, x.n_cols);
        for(unsigned int i = 0; i < x.n_rows; i++)
        {
            for(unsigned int j = 0; j < x.n_cols; j++)
            {
                check_interrupt_periodically(i * x.n_cols + j);
                result(i, j) = this->link( (double) x(i, j), i);
            }
        }
        return result;
    };
    // Evaluate the inverse-link slope at each link value in `x`.
    const arma::mat derivative_inverse_link(const arma::mat &x) const
    {
        arma::mat result(x.n_rows, x.n_cols);
        for(unsigned int i = 0; i < x.n_rows; i++)
        {
            for(unsigned int j = 0; j < x.n_cols; j++)
            {
                check_interrupt_periodically(i * x.n_cols + j);
                result(i, j) = this->derivative_inverse_link( (double) x(i, j), i);
            }
        }
        return result;
    };
    // Transform observations in `x` elementwise for the autoregressive terms.
    const arma::mat observation_trafo(const arma::mat &x) const
    {
      arma::mat result(x.n_rows, x.n_cols);
        for(unsigned int i = 0; i < x.n_rows; i++)
        {
            for(unsigned int j = 0; j < x.n_cols; j++)
            {
                check_interrupt_periodically(i * x.n_cols + j);
                result(i, j) = this->observation_trafo( (double) x(i, j), i);
            }
        }
        return result;
    };
    // Transform past link values in `x` elementwise for the feedback terms.
    const arma::mat link_trafo(const arma::mat &x) const
    {  
      arma::mat result(x.n_rows, x.n_cols);
        for(unsigned int i = 0; i < x.n_rows; i++)
        {
            for(unsigned int j = 0; j < x.n_cols; j++)
            {
                check_interrupt_periodically(i * x.n_cols + j);
                result(i, j) = this->link_trafo( (double) x(i, j), i);
            }
        }
        return result;
    };
    // Evaluate the feedback transformation slope at each link value in `x`.
    const arma::mat derivative_link_trafo(const arma::mat &x) const
    {
        arma::mat result(x.n_rows, x.n_cols);
        for(unsigned int i = 0; i < x.n_rows; i++)
        {
            for(unsigned int j = 0; j < x.n_cols; j++)
            {
                check_interrupt_periodically(i * x.n_cols + j);
                result(i, j) = this->derivative_link_trafo( (double) x(i, j), i);
            }
        }
        return result;
    };

    // Purpose
    //   Return individual likelihood contributions in a location-by-time matrix.
    //
    // Called by
    //   - The DGLM dispersion objective and likelihood history in dglmstarma.cpp.
    //   - The matrix overload of Family::log_likelihood().
    //
    // Inputs and requirements
    //   - Observation, mean and dispersion rows share the same location order.
    //   - One mean or dispersion column is reused over all time columns.
    //
    // Result and effects
    //   - One likelihood contribution per observation, before summation.
    template <typename Observations, typename Expectations, typename Dispersion>
    arma::mat log_likelihood_matrix(const Observations &observations, const Expectations &expectations,
                                    const Dispersion &dispersion_) const
    {
        arma::mat result(observations.n_rows, observations.n_cols);
        for (arma::uword j = 0; j < observations.n_cols; ++j)
        {
            const double *observed = observations.colptr(j);
            // A single column supplies time-constant values by location.
            const double *expected = expectations.colptr(expectations.n_cols == 1 ? 0 : j);
            const double *dispersion = dispersion_.colptr(dispersion_.n_cols == 1 ? 0 : j);
            double *contributions = result.colptr(j);
            for (arma::uword i = 0; i < observations.n_rows; ++i)
            {
                check_interrupt_periodically(j * observations.n_rows + i);
                contributions[i] = this->log_likelihood(observed[i], expected[i], dispersion[i], i);
            }
        }
        return result;
    };
    // Evaluate the elementwise (quasi-)log-likelihood for observation, mean, and dispersion
    // matrices.
    // A single column of `expectations` or `dispersion_` is reused over time.
    const arma::mat log_likelihood(const arma::mat &observations, const arma::mat &expectations, const arma::mat &dispersion_) const
    {
        return log_likelihood_matrix(observations, expectations, dispersion_);
    }

    // Purpose
    //   Sum likelihood contributions directly from the stacked fitting window.
    //
    // Called by
    //   - Model::log_likelihood() during optimization and final diagnostics.
    //
    // Inputs and requirements
    //   - observations and expectations have matching indices, with locations contiguous within
    //     time.
    //   - dispersion_at returns the dispersion at the same stacked index.
    //
    // Result and effects
    //   - The sum uses two accumulators to preserve Armadillo's order for contiguous inputs.
    template <typename DispersionAt>
    double sum_log_likelihood(const arma::subview_col<double> &observations,
                              const arma::vec &expectations, const DispersionAt &dispersion_at) const
    {
        const double *observed = observations.colptr(0);
        // Match the two accumulators used by arma::accu for a contiguous matrix.
        double even = 0.0;
        double odd = 0.0;
        arma::uword i = 0;
        for (; i + 1 < observations.n_elem; i += 2) {
            check_interrupt_periodically(i);
            even += log_likelihood(observed[i], expectations[i], dispersion_at(i), i);
            odd += log_likelihood(observed[i + 1], expectations[i + 1], dispersion_at(i + 1), i + 1);
        }
        if (i < observations.n_elem) {
            check_interrupt_periodically(i);
            even += log_likelihood(observed[i], expectations[i], dispersion_at(i), i);
        }
        return even + odd;
    }

    // Compute the deviance contributions for matching `observations` and `expectations`.
    const arma::mat deviance_residual(const arma::mat &observations, const arma::mat &expectations) const
    {
      arma::mat result(observations.n_rows, observations.n_cols);
      if(this->valid_expectation(expectations)){
        for(unsigned int i = 0; i < observations.n_rows; i++)
        {
            for(unsigned int j = 0; j < observations.n_cols; j++)
            {
                check_interrupt_periodically(i * observations.n_cols + j);
                result(i, j) = this->deviance_residual( (double) observations(i, j), (double) expectations(i, j), i); 
            }
        }
      } else {
        Rcpp::stop("Invalid expectations for deviance residuals.");
      }
      return result;
    };
    // Compute the Pearson contributions for matching `observations` and `expectations`.
    const arma::mat pearson_residual(const arma::mat &observations, const arma::mat &expectations) const
    {
      arma::mat result(observations.n_rows, observations.n_cols);
      if(this->valid_expectation(expectations)){
        for(unsigned int i = 0; i < observations.n_rows; i++)
        {
            for(unsigned int j = 0; j < observations.n_cols; j++)
            {
                check_interrupt_periodically(i * observations.n_cols + j);
                result(i, j) = this->pearson_residual( (double) observations(i, j), (double) expectations(i, j), i); 
            }
        }
      } else {
        Rcpp::stop("Invalid expectations for Pearson residuals.");
      }
      return result;
    };
    // Evaluate the marginal variances for the given means and dispersions.
    virtual const arma::mat variance_fun(const arma::mat &expectations, const arma::mat &dispersion_) const = 0;

    // Sample at the location means in `expectation` using the family's stored settings.
    const arma::vec sample(const arma::vec &expectation) const
    {
        check_sampling_expectation(expectation);
        if(this->use_dependence){
            return random_observation(expectation);
        } else {
            return random_observation_independent(expectation);
        }
    };
    // Sample at the location means in `expectation` using supplied dispersions `dispersion_`.
    const arma::vec sample(const arma::vec &expectation, const arma::vec &dispersion_) const
    {
        check_sampling_expectation(expectation);
        if(this->use_dependence){
            return random_observation(expectation, dispersion_);
        } else {
            return random_observation_independent(expectation, dispersion_);
        }
    };
    // Check whether candidate means in `x` are in the family domain.
    virtual const bool valid_expectation(const arma::mat &x) const = 0;
    // Check whether `x` contains admissible means for fitting. The default uses the family's
    // sampling domain.
    virtual bool valid_fit_expectation(const arma::mat &x) const
    {
        return valid_expectation(x);
    }
private:
    void check_sampling_expectation(const arma::vec &expectation) const;
};

#endif
