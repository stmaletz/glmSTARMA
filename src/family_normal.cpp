/*
-----------------------------------------------------------------------------
    File: family_normal.cpp
    Purpose: Implement Gaussian sampling, likelihood and link functions
    Author: Steffen Maletz
    Last modified: 2026-12-17
-----------------------------------------------------------------------------
*/

#include "glmstarma.h"
#include "family_distributions.h"

/*
    Random number generators for Normal family
    Uses inversion method for dependence case
*/

// `expectation` supplies the mean at each location.
const arma::vec Normal::random_observation_independent(const arma::vec &expectation) const
{
  if(!this->const_dispersion && dispersion_matrix.n_cols != 1)
  {
    Rcpp::stop("Dispersion is not constant. Cannot generate new observations without new dispersion values.");
  }
  arma::vec observations(expectation.n_elem, arma::fill::randn);
  if(this->const_dispersion)
  {
    observations *= std::sqrt(dispersion);
  } else {
    observations %= arma::sqrt(dispersion_matrix.col(0));
  }
  observations += expectation;
  return observations;
}

// Draw with copula dependence across locations.
// `expectation` supplies the mean at each location.
const arma::vec Normal::random_observation(const arma::vec &expectation) const
{
    if(!this->const_dispersion && dispersion_matrix.n_cols != 1)
    {
      Rcpp::stop("Dispersion is not constant. Cannot generate new observations without new dispersion values.");
    }
    arma::vec observations(expectation.n_elem, arma::fill::zeros);
    arma::vec copula_values(expectation.n_elem);
    copula_values = Rcpp::as<arma::vec>(this->copula_sample(1, this->copula_object));
    double disp;
    for(unsigned int i = 0; i < expectation.n_elem; i++)
    {
        disp = this->const_dispersion ? dispersion : dispersion_matrix(i, 0);
        observations(i) = R::qnorm( copula_values(i), expectation(i), std::sqrt(disp), true, false );
    }
    return observations;
}


// Draw independently across locations.
// `expectation` and `dispersion_` supply the means and dispersions by location.
const arma::vec Normal::random_observation_independent(const arma::vec &expectation, const arma::vec &dispersion_) const
{
  arma::vec observations(expectation.n_elem, arma::fill::randn);
  observations %= arma::sqrt(dispersion_);
  observations += expectation;
  return observations;
}

// Draw with copula dependence across locations.
// `expectation` and `dispersion_` supply the means and dispersions by location.
const arma::vec Normal::random_observation(const arma::vec &expectation, const arma::vec &dispersion_) const
{
    arma::vec observations(expectation.n_elem, arma::fill::zeros);
    arma::vec copula_values(expectation.n_elem);
    copula_values = Rcpp::as<arma::vec>(this->copula_sample(1, this->copula_object));
    double disp;
    for(unsigned int i = 0; i < expectation.n_elem; i++)
    {
        disp = dispersion_(i);
        observations(i) = R::qnorm( copula_values(i), expectation(i), std::sqrt(disp), true, false );
    }
    return observations;
}


/*
  Log-Likelihood for Normal family
*/

// `observation` is the response and `expectation` is its mean, with dispersion `dispersion_`.
const double Normal::log_likelihood(const double &observation, const double &expectation, const double &dispersion_, arma::uword) const 
{
  return R::dnorm(observation, expectation, std::sqrt(dispersion_), true);
}

/*
  Deviance and Pearson residuals for Normal family
*/

// `observation` is the response and `expectation` is its fitted mean.
const double Normal::deviance_residual(const double &observation, const double &expectation, arma::uword) const
{
    return std::pow(observation - expectation, 2);
}

// Compute the squared residual.
// `observation` is the response and `expectation` is its fitted mean.
const double Normal::pearson_residual(const double &observation, const double &expectation, arma::uword) const
{
    return std::pow(observation - expectation, 2);
}


/*
  Additional methods for Normal family
*/

// Check that all candidate Gaussian means in `x` are finite.
const bool Normal::valid_expectation(const arma::mat &x) const 
{
  return x.is_finite();
}

// Return `dispersion_` as the Gaussian variance.
const arma::mat Normal::variance_fun(const arma::mat &, const arma::mat &dispersion_) const
{
    return dispersion_;
}




/*
    Define various link functions for the Normal family
*/




/*
    Define identity link, i.e. g(mu) = mu
    Observation transformation: h(y) = y
    Link transformation: h(psi) = psi
*/

class LinearNormal : public Normal {
  protected:
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
  public:
    // Configure the Gaussian family with an identity link.
    // Dispersion may be shared or vary by location or time.
    // `copula_obj` optionally supplies dependence across locations.
    LinearNormal(const Rcpp::RObject &dispersion, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : Normal(dispersion, true, false, copula_obj, "identity"){};
    // Destroy the LinearNormal object.
    ~LinearNormal() = default;
};


// Map link value `x` to a mean with the identity inverse link.
const double LinearNormal::inverse_link(const double x, arma::uword) const
{
  return x;
}

// Map mean `x` to the link scale with the identity link.
const double LinearNormal::link(const double x, arma::uword) const
{
  return x;
}

// Evaluate the identity inverse-link slope at link value `x`.
const double LinearNormal::derivative_inverse_link(const double x, arma::uword) const
{
  return 1.0;
}


// Use observed value `x` directly in autoregression.
const double LinearNormal::observation_trafo(const double x, arma::uword) const
{
  return x;
}


/*
    Define log-link
    Will only result in "good" results for non-negative data, or only few negative data points (close to zero)
    Link function: g(mu) = log(mu)
    Observation transformation: h(y) = log(|y|)
    Link transformation: h(psi) = psi
*/

class LogNormal : public Normal {
  protected:
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
  public:
    // Configure the Gaussian family with a log link.
    // Dispersion may be shared or vary by location or time.
    // `copula_obj` optionally supplies dependence across locations.
    LogNormal(const Rcpp::RObject &dispersion, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : Normal(dispersion, true, false, copula_obj, "log"){};
    // Destroy the LogNormal object.
    ~LogNormal() = default;
};


// Map link value `x` to a mean with the log inverse link.
const double LogNormal::inverse_link(const double x, arma::uword) const
{
  return exp(x);
}

// Map mean `x` to the link scale with the log link.
const double LogNormal::link(const double x, arma::uword) const
{
  return std::log(x);
}

// Evaluate the log inverse-link slope at link value `x`.
const double LogNormal::derivative_inverse_link(const double x, arma::uword) const
{
  return exp(x);
}


// Use the log of the absolute observation `x`, with a small positive substitute for zero.
const double LogNormal::observation_trafo(const double x, arma::uword) const
{
    double y = x < 0 ? -x : x;
    y = (y == 0.0) ? 1e-8 : y;
    return log(y);
}


/*
  Inverse link for Normal family, i.e. g(mu) = 1/mu
    Observation transformation: h(y) = 1/y
    Link transformation: h(psi) = psi
  Only for positive data implemented
*/

class InverseNormal : public Normal {
  protected:
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
  public:
    // Configure the Gaussian family with a reciprocal link.
    // Dispersion may be shared or vary by location or time.
    // `copula_obj` optionally supplies dependence across locations.
    InverseNormal(const Rcpp::RObject &dispersion, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : Normal(dispersion, true, true, copula_obj, "inverse"){};
    // Destroy the InverseNormal object.
    ~InverseNormal() = default;
};


// Map link value `x` to a mean with the reciprocal inverse link.
const double InverseNormal::inverse_link(const double x, arma::uword) const
{
  return 1.0 / x;
}

// Map mean `x` to the link scale with the reciprocal link.
const double InverseNormal::link(const double x, arma::uword) const
{
  return 1.0 / x;
}

// Evaluate the reciprocal inverse-link slope at link value `x`.
const double InverseNormal::derivative_inverse_link(const double x, arma::uword) const
{
  return -1.0 / (x * x);
}


// Use the reciprocal of observed value `x` for autoregression.
const double InverseNormal::observation_trafo(const double x, arma::uword) const
{
  return 1.0 / x;
}


// Create the Gaussian family with the configured link.
// `family` supplies the R family settings, and `copula_obj` supplies spatial dependence.
Normal* Normal::create(const Rcpp::List &family, const Rcpp::Nullable<Rcpp::S4> &copula_obj)
{
  std::string link = Rcpp::as<std::string>(family["link"]);
  Rcpp::RObject dispersion_ = family["dispersion"];
  if(link == "log")
  {
    return new LogNormal(dispersion_, copula_obj);
  } 
  else if(link == "identity") 
  {
    return new LinearNormal(dispersion_, copula_obj);
  } 
  else if(link == "inverse") 
  {
    return new InverseNormal(dispersion_, copula_obj);
  } 
  else
  {
    throw std::invalid_argument("The desired link is currently not yet implemented.");
  }
}
