/*
-----------------------------------------------------------------------------
    File: family_gamma.cpp
    Purpose: Implement Gamma sampling, likelihood and link functions
    Author: Steffen Maletz
    Last modified: 2026-12-17
-----------------------------------------------------------------------------
*/

#include "glmstarma.h"
#include "family_distributions.h"


/*
  Random number generators for Gamma family
  These either use functions from R's stats package or use inversion method on copula samples
*/

// `expectation` supplies the mean at each location.
const arma::vec Gamma::random_observation_independent(const arma::vec &expectation) const
{
  if(!this->const_dispersion && dispersion_matrix.n_cols != 1)
  {
    Rcpp::stop("Dispersion is not constant. Cannot generate new observations without new dispersion values.");
  }
  arma::vec observations(expectation.n_elem, arma::fill::zeros);
  double shap;
  for(unsigned int i = 0; i < expectation.n_elem; i++)
  {
    shap = this->const_dispersion ? shape : shape_matrix(i, 0);
    observations(i) = Rcpp::as<double>(Rcpp::rgamma(1, shap, expectation(i) * (1.0 / shap)));
  }
  return observations;
}

// Draw with copula dependence across locations.
// `expectation` supplies the mean at each location.
const arma::vec Gamma::random_observation(const arma::vec &expectation) const
{
    if(!this->const_dispersion && dispersion_matrix.n_cols != 1)
    {
      Rcpp::stop("Dispersion is not constant. Cannot generate new observations without new dispersion values.");
    }
    arma::vec observations(expectation.n_elem, arma::fill::zeros);
    arma::vec copula_values(expectation.n_elem);
    copula_values = Rcpp::as<arma::vec>(this->copula_sample(1, this->copula_object));
    double shap;
    for(unsigned int i = 0; i < expectation.n_elem; i++)
    {
        shap = this->const_dispersion ? shape : shape_matrix(i, 0);
        observations(i) = R::qgamma( copula_values(i), shap, expectation(i) * (1.0 / shap), true, false );
    }
    return observations;
}

// Draw independently across locations.
// `expectation` and `dispersion_` supply the means and dispersions by location.
const arma::vec Gamma::random_observation_independent(const arma::vec &expectation, const arma::vec &dispersion_) const
{
  arma::vec observations(expectation.n_elem, arma::fill::zeros);
  double shap;
  for(unsigned int i = 0; i < expectation.n_elem; i++)
  {
    shap = 1.0 / dispersion_(i);
    observations(i) = Rcpp::as<double>(Rcpp::rgamma(1, shap, expectation(i) * dispersion_(i)));
  }
  return observations;
}

// Draw with copula dependence across locations.
// `expectation` and `dispersion_` supply the means and dispersions by location.
const arma::vec Gamma::random_observation(const arma::vec &expectation, const arma::vec &dispersion_) const
{
    arma::vec observations(expectation.n_elem, arma::fill::zeros);
    arma::vec copula_values(expectation.n_elem);
    copula_values = Rcpp::as<arma::vec>(this->copula_sample(1, this->copula_object));
    double shap;
    for(unsigned int i = 0; i < expectation.n_elem; i++)
    {
        shap = 1.0 / dispersion_(i);
        observations(i) = R::qgamma( copula_values(i), shap, expectation(i) * dispersion_(i), true, false );
    }
    return observations;
}


/*
  Log-likelihood for Gamma family
*/
// `observation` is the response and `expectation` is its mean, with dispersion `dispersion_`.
const double Gamma::log_likelihood(const double &observation, const double &expectation, const double &dispersion_, arma::uword) const 
{
  double shap = 1.0 / dispersion_;
  return R::dgamma(observation, shap, expectation * dispersion_, true);
}


/*
    Deviance and Pearson residuals for Gamma family
*/
// `observation` is the response and `expectation` is its fitted mean.
const double Gamma::deviance_residual(const double &observation, const double &expectation, arma::uword) const
{
    return 2.0 * ((observation - expectation) / expectation - std::log(observation / expectation ) );  
}

// Compute the squared Pearson residual before applying dispersion.
// `observation` is the response and `expectation` is its fitted mean.
const double Gamma::pearson_residual(const double &observation, const double &expectation, arma::uword) const
{
    return std::pow(observation - expectation, 2) / std::pow(expectation, 2);
}


/*
  Additional methods for Gamma family
*/

// Check that all candidate means in `x` are finite and strictly positive.
const bool Gamma::valid_expectation(const arma::mat &x) const 
{
  return x.is_finite() && arma::all(arma::vectorise(x) > 0.0);
}

// Evaluate the gamma variance at means `expectations` and dispersions `dispersion_`.
const arma::mat Gamma::variance_fun(const arma::mat &expectations, const arma::mat &dispersion_) const
{
    return (expectations % expectations) % dispersion_;
}

/*
    Define log-model, i.e., g(mu) = log(mu)
    Observation transformation: h(y) = log(y)
    Link transformation: h(psi) = psi
*/

class LogGamma : public Gamma {
  protected:
    const double added_constant;
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
  public:
    // Configure the gamma family with a log link.
    // Dispersion may be shared or vary by location or time.
    // `constant` offsets observations before taking logs.
    // `copula_obj` optionally supplies dependence across locations.
    LogGamma(const Rcpp::RObject &dispersion, double constant, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : Gamma(dispersion, true, false, copula_obj, "log"), added_constant(constant){};
    // Destroy the LogGamma object.
    ~LogGamma() = default;
};


// Map link value `x` to a mean with the log inverse link.
const double LogGamma::inverse_link(const double x, arma::uword) const
{
  return std::exp(x);
}

// Map mean `x` to the link scale with the log link.
const double LogGamma::link(const double x, arma::uword) const
{
  return std::log(x);
}

// Evaluate the log inverse-link slope at link value `x`.
const double LogGamma::derivative_inverse_link(const double x, arma::uword) const
{
  return std::exp(x);
}


// Take the log of observed value `x` plus the configured offset for autoregression.
const double LogGamma::observation_trafo(const double x, arma::uword) const
{
  return std::log(x + added_constant);
}


/*
  Define various link functions for Gamma family
*/



/*
    Define linear, i.e. identity-model, i.e., g(mu) = mu
    Observation transformation: h(y) = y
    Link transformation: h(psi) = psi
*/

class LinearGamma : public Gamma {
  protected:
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
  public:
    // Configure the gamma family with an identity link.
    // Dispersion may be shared or vary by location or time.
    // `copula_obj` optionally supplies dependence across locations.
    LinearGamma(const Rcpp::RObject &dispersion, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : Gamma(dispersion, true, true, copula_obj, "identity"){};
    // Destroy the LinearGamma object.
    ~LinearGamma() = default;
};


// Map link value `x` to a mean with the identity inverse link.
const double LinearGamma::inverse_link(const double x, arma::uword) const
{
  return x;
}

// Map mean `x` to the link scale with the identity link.
const double LinearGamma::link(const double x, arma::uword) const
{
  return x;
}

// Evaluate the identity inverse-link slope at link value `x`.
const double LinearGamma::derivative_inverse_link(const double x, arma::uword) const
{
  return 1.0;
}


// Use observed value `x` directly in autoregression.
const double LinearGamma::observation_trafo(const double x, arma::uword) const
{
  return x;
}


/*
    Define inverse model, i.e., g(mu) = 1/mu
    Observation transformation: h(y) = 1/y
    Link transformation: h(psi) = psi
*/

class InverseGamma : public Gamma {
  protected:
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
  public:
    // Configure the gamma family with a reciprocal link.
    // Dispersion may be shared or vary by location or time.
    // `copula_obj` optionally supplies dependence across locations.
    InverseGamma(const Rcpp::RObject &dispersion, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : Gamma(dispersion, true, true, copula_obj, "inverse"){};
    // Destroy the InverseGamma object.
    ~InverseGamma() = default;
};


// Map link value `x` to a mean with the reciprocal inverse link.
const double InverseGamma::inverse_link(const double x, arma::uword) const
{
  return 1.0 / x;
}

// Map mean `x` to the link scale with the reciprocal link.
const double InverseGamma::link(const double x, arma::uword) const
{
  return 1.0 / x;
}

// Evaluate the reciprocal inverse-link slope at link value `x`.
const double InverseGamma::derivative_inverse_link(const double x, arma::uword) const
{
  return -1.0 / (x * x);
}


// Use the reciprocal of observed value `x` for autoregression.
const double InverseGamma::observation_trafo(const double x, arma::uword) const
{
  return 1.0 / x;
}


/*
    Factory methods for Gamma family
*/


// `family` supplies the R family settings, and `copula_obj` supplies spatial dependence.
Gamma* Gamma::create(const Rcpp::List &family, const Rcpp::Nullable<Rcpp::S4> &copula_obj)
{
  std::string link = Rcpp::as<std::string>(family["link"]);
  Rcpp::RObject dispersion = family["dispersion"];
  if(link == "log")
  {
    double constant = 1.0;
    if(family.containsElementNamed("const"))
    {
      Rcpp::NumericVector temp_const = family["const"];
      constant = temp_const[0];
    }
    return new LogGamma(dispersion, constant, copula_obj);
  } 
  else if(link == "identity") 
  {
    return new LinearGamma(dispersion, copula_obj);
  } 
  else if(link == "inverse") 
  {
    return new InverseGamma(dispersion, copula_obj);
  } 
  else
  {
    throw std::invalid_argument("The desired link is currently not yet implemented.");
  }
}
