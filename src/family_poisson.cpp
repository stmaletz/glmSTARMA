/*
-----------------------------------------------------------------------------
    File: family_poisson.cpp
    Purpose: Implement Poisson sampling, likelihood and link functions
    Author: Steffen Maletz
    Last modified: 2026-12-17
-----------------------------------------------------------------------------
*/

#include "glmstarma.h"
#include "family_distributions.h"
#include "soft_links.h"

/*
    Random number generators for Poisson family
*/
// `expectation` supplies the mean at each location.
const arma::vec Poisson::random_observation_independent(const arma::vec &expectation) const
{
  arma::vec observations(expectation.n_elem, arma::fill::zeros);
  for(unsigned int i = 0; i < expectation.n_elem; i++)
  {
    observations(i) = Rcpp::as<double>(Rcpp::rpois(1, expectation(i)));
  }
  return observations;
}

// Draw with copula dependence across locations.
// `expectation` supplies the mean at each location.
const arma::vec Poisson::random_observation(const arma::vec &expectation) const
{
  if(use_fast_sampling)
  {
    return random_observation_fast(expectation);
  }
  else
  {
    return random_observation_slow(expectation);
  }
}

// Draw independently across locations.
// `expectation` supplies the means. Dispersion is fixed at one.
const arma::vec Poisson::random_observation_independent(const arma::vec &expectation, const arma::vec &dispersion_) const
{
  return random_observation_independent(expectation);
}
// Draw with copula dependence across locations.
// `expectation` supplies the means. Dispersion is fixed at one.
const arma::vec Poisson::random_observation(const arma::vec &expectation, const arma::vec &dispersion_) const
{
  return random_observation(expectation);
}



/*
    Poisson process based generation of (multivariate) Poisson random variables
*/

// `expectation` supplies the mean at each location.
const arma::vec Poisson::random_observation_slow(const arma::vec &expectation) const
{
  arma::vec observations(expectation.n_elem, arma::fill::zeros);
  arma::uvec finished(expectation.n_elem, arma::fill::value(0));
  arma::vec copula_values(expectation.n_elem);
  arma::vec temp(expectation.n_elem, arma::fill::zeros);
  
  while (any(finished == 0))
  {
    copula_values = Rcpp::as<arma::vec>(this->copula_sample(1, this->copula_object));
    temp -= log(copula_values);
    finished = 1 * (temp > expectation);
    observations(arma::find(finished == 0)) += 1;
  }
  return observations;
}

/*
    Random number generation using inversion method on copula samples
*/

// `expectation` supplies the mean at each location.
const arma::vec Poisson::random_observation_fast(const arma::vec &expectation) const
{
    arma::vec observations(expectation.n_elem, arma::fill::zeros);
    arma::vec copula_values(expectation.n_elem);
    copula_values = Rcpp::as<arma::vec>(this->copula_sample(1, this->copula_object));
    for(unsigned int i = 0; i < expectation.n_elem; i++)
    {
        observations(i) = R::qpois( copula_values(i), expectation(i), true, false );
    }
    return observations;
}


/*
  Log-Likelihood for Poisson family
*/
// `observation` is the response and `expectation` is its mean.
const double Poisson::log_likelihood(const double &observation, const double &expectation, const double &dispersion_, arma::uword) const 
{
  return R::dpois( observation, expectation, true );
}

/*
  Deviance and Pearson residuals for Poisson family
*/

// `observation` is the response and `expectation` is its fitted mean.
const double Poisson::deviance_residual(const double &observation, const double &expectation, arma::uword) const
{
    if(observation == 0.0)
    {
        return 2.0 * expectation;
    } else {
        return 2.0 * (observation * std::log(observation / expectation) + expectation - observation);
    }
}

// Compute the squared Pearson residual before applying dispersion.
// `observation` is the response and `expectation` is its fitted mean.
const double Poisson::pearson_residual(const double &observation, const double &expectation, arma::uword) const
{
    return std::pow(observation - expectation, 2) / expectation;
}


/*
  Additional methods for Poisson family
*/

// Check that all candidate means in `x` are finite and strictly positive.
const bool Poisson::valid_expectation(const arma::mat &x) const 
{
  return x.is_finite() && arma::all(arma::vectorise(x) > 0.0);
}

// Evaluate the Poisson variance at `expectations` with unit dispersion.
const arma::mat Poisson::variance_fun(const arma::mat &expectations, const arma::mat &dispersion_) const
{
  return expectations;
}



/*
    Define various link functions for the Poisson family
*/




/*
  Define linear model, i.e. the 'identity' link of the Poisson distribution.
  This corresponds to the linear PSTARMA model from Maletz et al. (2024)
  Link function: g(mu) = mu
  Observation transformation: h(y) = y
  Link transformation: h(psi) = psi
*/

class LinearPoisson : public Poisson {
  protected:
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
  public:
    // Configure the Poisson family with an identity link.
    // `fast_sampling` selects quantile inversion for copula draws.
    // `copula_obj` optionally supplies dependence across locations.
    LinearPoisson(const bool &fast_sampling, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : Poisson(fast_sampling, true, true, copula_obj, "identity"){};
    // Destroy the LinearPoisson object.
    ~LinearPoisson() = default;
};

// Map link value `x` to a mean with the identity inverse link.
const double LinearPoisson::inverse_link(const double x, arma::uword) const
{
  return x;
}

// Map mean `x` to the link scale with the identity link.
const double LinearPoisson::link(const double x, arma::uword) const
{
  return x;
}

// Evaluate the identity inverse-link slope at link value `x`.
const double LinearPoisson::derivative_inverse_link(const double x, arma::uword) const
{
  return 1.0;
}


// Use observed value `x` directly in autoregression.
const double LinearPoisson::observation_trafo(const double x, arma::uword) const
{
  return x;
}


/*
  Define log-linear model, i.e. the 'log' link of the Poisson distribution.
  This results in the log-linear PSTARMA model from Maletz et al. (2024)
  Link function: g(mu) = log(mu)
  Observation transformation: h(y) = log(y + constant)
  Link transformation: h(psi) = psi
*/

class LogPoisson : public Poisson {
  protected:
    const double added_constant;
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
  public:
    // Configure the Poisson family with a log link.
    // `constant` offsets observations before taking logs.
    // `fast_sampling` selects quantile inversion for copula draws.
    // `copula_obj` optionally supplies dependence across locations.
    LogPoisson(const bool &fast_sampling, double constant, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : Poisson(fast_sampling, true, false, copula_obj, "log"), added_constant(constant){};
    // Destroy the LogPoisson object.
    ~LogPoisson() = default;
};

// Map link value `x` to a mean with the log inverse link.
const double LogPoisson::inverse_link(const double x, arma::uword) const
{
  return exp(x);
}

// Map mean `x` to the link scale with the log link.
const double LogPoisson::link(const double x, arma::uword) const
{
  return std::log(x);
}

// Evaluate the log inverse-link slope at link value `x`.
const double LogPoisson::derivative_inverse_link(const double x, arma::uword) const
{
  return exp(x);
}


// Take the log of observed value `x` plus the configured offset for autoregression.
const double LogPoisson::observation_trafo(const double x, arma::uword) const
{
  return log(x + added_constant);
}


/*
  Define square root model, i.e. the 'sqrt' link of the Poisson distribution.
  Link function: g(mu) = sqrt(mu)
  Observation transformation: h(y) = 2.0 * sqrt(y + 3/8) Anscombe transformation (Outdated, because caused problems)
  Link transformation: h(psi) = psi
*/

class SqrtPoisson : public Poisson {
  protected:
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
  public:
    // Configure the Poisson family with a square-root link.
    // `fast_sampling` selects quantile inversion for copula draws.
    // `copula_obj` optionally supplies dependence across locations.
    SqrtPoisson(const bool &fast_sampling, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : Poisson(fast_sampling, true, true, copula_obj, "sqrt"){};
    // Destroy the SqrtPoisson object.
    ~SqrtPoisson() = default;
};


// Map link value `x` to a mean with the square-root inverse link.
const double SqrtPoisson::inverse_link(const double x, arma::uword) const
{
  return pow(x, 2);
}

// Map mean `x` to the link scale with the square-root link.
const double SqrtPoisson::link(const double x, arma::uword) const
{
  return std::sqrt(x);
}

// Evaluate the square-root inverse-link slope at link value `x`.
const double SqrtPoisson::derivative_inverse_link(const double x, arma::uword) const
{
  return 2 * x;
}

// Use the square root of observed count `x` for autoregression.
const double SqrtPoisson::observation_trafo(const double x, arma::uword) const
{
  // return std::sqrt(x + 3.0 / 8.0) * 2.0;
  return std::sqrt(x);
}


/*
  Define approximately linear model, i.e. the 'softplus' link of the Poisson distribution from the work of Jahn et al. (2023)
  Link function: g(mu) = log(1 + exp(mu/constant)) * constant
  Observation transformation: h(y) = y
  Link transformation: h(psi) = log(1 + exp(psi/constant)) * constant = mu
*/

class SoftPlusPoisson : public Poisson {
  protected:
    const double tuning_param;
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
    virtual const double link_trafo(const double x, arma::uword) const;
    virtual const double derivative_link_trafo(const double x, arma::uword) const;
  public:
    // Configure the Poisson family with a softplus link.
    // `constant` controls link smoothing.
    // `fast_sampling` selects quantile inversion for copula draws.
    // `copula_obj` optionally supplies dependence across locations.
    SoftPlusPoisson(const bool &fast_sampling, double constant, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : Poisson(fast_sampling, false, false, copula_obj, "softplus"), tuning_param(constant){};
    // Destroy the SoftPlusPoisson object.
    ~SoftPlusPoisson() = default;
};



// Map link value `x` to a mean with the softplus inverse link.
const double SoftPlusPoisson::inverse_link(const double x, arma::uword) const
{
  return soft_links::softplus_mean(x, tuning_param);
}

// Map mean `x` to the link scale with the softplus link.
const double SoftPlusPoisson::link(const double x, arma::uword) const
{
  return soft_links::softplus_link(x, tuning_param);
}

// Evaluate the softplus inverse-link slope at link value `x`.
const double SoftPlusPoisson::derivative_inverse_link(const double x, arma::uword) const
{
  return soft_links::logistic(x / tuning_param);
}


// Use observed value `x` directly in autoregression.
const double SoftPlusPoisson::observation_trafo(const double x, arma::uword) const
{
  return x;
}

// Apply softplus to past link value `x` for feedback.
const double SoftPlusPoisson::link_trafo(const double x, arma::uword) const
{
  return soft_links::softplus_mean(x, tuning_param);
}

// Evaluate the feedback transformation slope at link value `x`.
const double SoftPlusPoisson::derivative_link_trafo(const double x, arma::uword) const
{
  return soft_links::logistic(x / tuning_param);
}


/*
  Factory methods for Poisson family
*/

// `family` supplies the R family settings, and `copula_obj` supplies spatial dependence.
Poisson* Poisson::create(const Rcpp::List &family, const Rcpp::Nullable<Rcpp::S4> &copula_obj)
{
    std::string link = Rcpp::as<std::string>(family["link"]);
    bool fast_sampling = true;
    if (copula_obj.isNotNull()) {
        const Rcpp::LogicalVector fast_sample = family["fast_sampling"];
        fast_sampling = is_true(all(fast_sample));
    }
    if(link == "log")
    {
      double constant = 1.0;
      if(family.containsElementNamed("const"))
      {
        Rcpp::NumericVector temp_const = family["const"];
        constant = temp_const[0];
      }
      return new LogPoisson(fast_sampling, constant, copula_obj);
    } 
    else if(link == "identity") 
    {
      return new LinearPoisson(fast_sampling, copula_obj);
    } 
    else if(link == "sqrt")
    {
      return new SqrtPoisson(fast_sampling, copula_obj);
    }
    else if(link == "softplus") 
    {
      double constant = 1.0;
      if(family.containsElementNamed("const"))
      {
        Rcpp::NumericVector temp_const = family["const"];
        constant = temp_const[0];
      }
      return new SoftPlusPoisson(fast_sampling, constant, copula_obj);
    } 
    else 
    {
      throw std::invalid_argument("The desired link is currently not yet implemented.");
    }
}
