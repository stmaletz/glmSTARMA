/*
-----------------------------------------------------------------------------
    File: family.cpp
    Purpose: Dispatch native family construction and share binomial calculations
    Author: Steffen Maletz
    Last modified: 2026-12-17
-----------------------------------------------------------------------------
*/

// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins(cpp17)]]
#include "glmstarma.h"
#include "family_distributions.h"

namespace binomial {

    // Purpose
    //   Expand binomial trial counts to a stack of locations.
    //
    // Called by
    //   - binomial::valid_expectation() and binomial::variance() for location-specific trial
    //     counts.
    //
    // Inputs and requirements
    //   - rows must comprise complete sets of the supplied locations.
    //
    // Result and effects
    //   - Trial counts repeated in the same row order as the stacked means.
    static arma::vec trial_counts(const arma::uvec &sizes, arma::uword rows)
    {
        if(sizes.is_empty() || rows % sizes.n_elem != 0) {
            Rcpp::stop("Binomial trial counts do not match the number of rows.");
        }
        return arma::repmat(arma::conv_to<arma::vec>::from(sizes), rows / sizes.n_elem, 1);
    }

    // Purpose
    //   Test conditional means against the binomial trial limits.
    //
    // Called by
    //   - Binomial and QuasiBinomial when checking means for fitting or sampling.
    //
    // Inputs and requirements
    //   - Each mean is a finite count-scale value. sizes supplies shared or location-specific
    //     limits.
    //   - include_boundaries determines whether zero and the full trial count are admissible.
    //
    // Result and effects
    //   - TRUE when all means are admissible under those limits.
    bool valid_expectation(const arma::mat &means, const arma::uvec &sizes, bool include_boundaries)
    {
        if (!means.is_finite() || !arma::all(arma::vectorise(means) >= 0.0) ||
            (!include_boundaries && arma::any(arma::vectorise(means) == 0.0))) {
            return false;
        }
        if(sizes.n_elem == 1) {
            return include_boundaries ? arma::all(arma::vectorise(means) <= sizes(0)) :
                                        arma::all(arma::vectorise(means) < sizes(0));
        }
        const arma::vec row_sizes = trial_counts(sizes, means.n_rows);
        const arma::mat upper = arma::repmat(row_sizes, 1, means.n_cols);
        return include_boundaries ? arma::all(arma::vectorise(means <= upper)) :
                                    arma::all(arma::vectorise(means < upper));
    }

    // Purpose
    //   Compute the binomial variance on the count scale.
    //
    // Called by
    //   - Binomial::variance_fun() and QuasiBinomial::variance_fun().
    //
    // Inputs and requirements
    //   - means holds expected counts. sizes gives their corresponding trial counts.
    //
    // Result and effects
    //   - A matrix of binomial variances with the input shape.
    arma::mat variance(arma::mat means, const arma::uvec &sizes)
    {
        if(sizes.n_elem == 1) {
            means /= sizes(0);
            means %= (1.0 - means);
            means *= sizes(0);
        } else {
            const arma::vec row_sizes = trial_counts(sizes, means.n_rows);
            means.each_col() /= row_sizes;
            means %= (1.0 - means);
            means.each_col() %= row_sizes;
        }
        return means;
    }
}

// Purpose
//   Reject invalid means before drawing observations.
//
// Called by
//   - The two Family::sample() overloads used by simulation and sampled forecasting.
//
// Inputs and requirements
//   - expectation represents response-scale means for the current time step.
//   - Zero is a valid sampling mean for the Poisson, quasi-Poisson and negative-binomial families.
//
// Result and effects
//   - Raises an error before drawing if one or more means are outside the sampling domain.
void Family::check_sampling_expectation(const arma::vec &expectation) const
{
    const bool count_family = family_in_R == "poisson" || family_in_R == "quasipoisson" ||
                              family_in_R == "negative_binomial";
    const bool valid = count_family ? expectation.is_finite() && arma::all(expectation >= 0.0) :
                                     valid_expectation(expectation);
    if (!valid) {
        Rcpp::stop("Invalid conditional mean for sampling from the '%s' family.", family_in_R.c_str());
    }
}

using namespace Rcpp;

// Purpose
//   Select the distribution and link implementation specified by the R family.
//
// Called by
//   - The native GLM and DGLM fit, simulation and prediction entry points.
//
// Inputs and requirements
//   - family supplies parameters in the format created by the public R family constructor.
//   - An optional copula supplies contemporaneous dependence for sampling.
//
// Result and effects
//   - A newly allocated family owned by the caller.
Family * Family::create(const Rcpp::List &family, const Rcpp::Nullable<Rcpp::S4> &copula_obj)
{
  std::string distribution = Rcpp::as<std::string>(family["distribution"]);
  if(distribution == "poisson")
  {
    return Poisson::create(family, copula_obj);
  }
  else if(distribution == "negative_binomial")
  {
    return NegativeBinomial::create(family, copula_obj);
  }
  else if(distribution == "binomial")
  {
    return Binomial::create(family, copula_obj);
  }
  else if(distribution == "quasibinomial")
  {
    return QuasiBinomial::create(family, copula_obj);
  }
  else if(distribution == "quasipoisson")
  {
    return QuasiPoisson::create(family, copula_obj);
  }
  else if(distribution == "gamma")
  {
    return Gamma::create(family, copula_obj);
  }
  else if(distribution == "inverse_gaussian")
  {
    return InverseGauss::create(family, copula_obj);
  }
  else if(distribution == "gaussian")
  {
    return Normal::create(family, copula_obj);
  }
  else 
  {
    throw std::invalid_argument("The desired distribution is currently not yet implemented.");
  }
}
