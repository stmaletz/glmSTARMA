/*
-----------------------------------------------------------------------------
    File: family_negative_binomial.cpp
    Purpose: Implement negative binomial sampling, likelihood and link functions
    Author: Steffen Maletz
    Last modified: 2026-12-17
-----------------------------------------------------------------------------
*/

#include "glmstarma.h"
#include "family_distributions.h"
#include "soft_links.h"


/*
  Random number generators for Negative Binomial family
  These either use functions from R's stats package or use inversion method on copula samples
*/
// `expectation` supplies the mean at each location.
const arma::vec NegativeBinomial::random_observation_independent(const arma::vec &expectation) const
{
  if(!this->const_dispersion && dispersion_matrix.n_cols != 1)
  {
    Rcpp::stop("Dispersion is not constant. Cannot generate new observations without new dispersion values.");
  }
  arma::vec observations(expectation.n_elem, arma::fill::zeros);
  double disp;
  for(unsigned int i = 0; i < expectation.n_elem; i++)
  {
    disp = this->const_dispersion ? dispersion : dispersion_matrix(i, 0);
    if(disp == 0.0)
    {
      observations(i) = Rcpp::as<double>(Rcpp::rpois(1, expectation(i)));
    } else {
      observations(i) = Rcpp::as<double>(Rcpp::rnbinom_mu(1, 1.0 / disp, expectation(i)));
    }
  }
  return observations;
}

// Draw with copula dependence across locations.
// `expectation` supplies the mean at each location.
const arma::vec NegativeBinomial::random_observation(const arma::vec &expectation) const
{
    if(!this->const_dispersion && dispersion_matrix.n_cols != 1)
    {
      Rcpp::stop("Dispersion is not constant. Cannot generate new observations without new dispersion values.");
    }
    arma::vec observations(expectation.n_elem, arma::fill::zeros);
    arma::vec copula_values(expectation.n_elem);
    double disp;
    copula_values = Rcpp::as<arma::vec>(this->copula_sample(1, this->copula_object));
    for(unsigned int i = 0; i < expectation.n_elem; i++)
    {
        disp = this->const_dispersion ? dispersion : dispersion_matrix(i, 0);
        if(disp == 0.0)
        {
          observations(i) = R::qpois( copula_values(i), expectation(i), true, false );
        } else {
          observations(i) = R::qnbinom_mu( copula_values(i), 1.0 / disp, expectation(i), true, false );
        }
    }
    return observations;
}


// Draw independently across locations.
// `expectation` and `dispersion_` supply the means and dispersions by location.
const arma::vec NegativeBinomial::random_observation_independent(const arma::vec &expectation, const arma::vec &dispersion_) const
{
  arma::vec observations(expectation.n_elem, arma::fill::zeros);
  for(unsigned int i = 0; i < expectation.n_elem; i++)
  {
    if(dispersion_(i) == 0.0)
    {
      observations(i) = Rcpp::as<double>(Rcpp::rpois(1, expectation(i)));
    } else {
      observations(i) = Rcpp::as<double>(Rcpp::rnbinom_mu(1, 1.0 / dispersion_(i), expectation(i)));
    }
  }
  return observations;
}

// Draw with copula dependence across locations.
// `expectation` and `dispersion_` supply the means and dispersions by location.
const arma::vec NegativeBinomial::random_observation(const arma::vec &expectation, const arma::vec &dispersion_) const
{
    arma::vec observations(expectation.n_elem, arma::fill::zeros);
    arma::vec copula_values(expectation.n_elem);
    copula_values = Rcpp::as<arma::vec>(this->copula_sample(1, this->copula_object));
    for(unsigned int i = 0; i < expectation.n_elem; i++)
    {
        if(dispersion_(i) == 0.0)
        {
          observations(i) = R::qpois( copula_values(i), expectation(i), true, false );
        } else {
          observations(i) = R::qnbinom_mu( copula_values(i), 1.0 / dispersion_(i), expectation(i), true, false );
        }
    }
    return observations;
}

/*
  Log-likelihood for Negative Binomial family
*/

// `observation` is the response and `expectation` is its mean, with dispersion `dispersion_`.
const double NegativeBinomial::log_likelihood(const double &observation, const double &expectation, const double &dispersion_, arma::uword) const 
{
  if(dispersion_ == 0.0)
  {
    return R::dpois( observation, expectation, true );
  }
  return R::dnbinom_mu(observation, 1.0 / dispersion_, expectation, true);
}

/*
  Deviance and Pearson residuals for Negative Binomial family
*/

// Return the placeholder value for the negative binomial deviance contribution.
const double NegativeBinomial::deviance_residual(const double &observation, const double &expectation, arma::uword) const
{
  return 1.0; // Not intended to be used
}

// Compute the squared Pearson residual before applying dispersion.
// `observation` is the response and `expectation` is its fitted mean.
const double NegativeBinomial::pearson_residual(const double &observation, const double &expectation, arma::uword) const
{
    return std::pow(observation - expectation, 2) / expectation;
}


/*
  Additional methods for Negative Binomial family
*/

// Check that all candidate means in `x` are finite and strictly positive.
const bool NegativeBinomial::valid_expectation(const arma::mat &x) const 
{
  return x.is_finite() && arma::all(arma::vectorise(x) > 0.0);
}

// Evaluate the negative binomial variance at means `expectations` and dispersions `dispersion_`.
const arma::mat NegativeBinomial::variance_fun(const arma::mat &expectations, const arma::mat &dispersion_) const
{
    return expectations + (expectations % expectations) % dispersion_;
}


/*
  Implementation of various link functions for Negative Binomial family
*/

/*
  Define linear, i.e. identity-model, i.e. link function: g(mu) = mu
  Observation transformation: h(y) = y
  Link transformation: h(psi) = psi
  This corresponds to the linear model from Maletz et al. (2024), but with negative binomial marginals.
*/

class LinearNegativeBinomial : public NegativeBinomial {
  protected:
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
  public:
    // Configure the negative binomial family with an identity link.
    // Dispersion may be shared or vary by location or time.
    // `copula_obj` optionally supplies dependence across locations.
    LinearNegativeBinomial(const Rcpp::RObject &dispersion, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : NegativeBinomial(dispersion, true, true, copula_obj, "identity"){};
    // Destroy the LinearNegativeBinomial object.
    ~LinearNegativeBinomial() = default;
};

// Map link value `x` to a mean with the identity inverse link.
const double LinearNegativeBinomial::inverse_link(const double x, arma::uword) const
{
  return x;
}

// Map mean `x` to the link scale with the identity link.
const double LinearNegativeBinomial::link(const double x, arma::uword) const
{
  return x;
}

// Evaluate the identity inverse-link slope at link value `x`.
const double LinearNegativeBinomial::derivative_inverse_link(const double x, arma::uword) const
{
  return 1.0;
}


// Use observed value `x` directly in autoregression.
const double LinearNegativeBinomial::observation_trafo(const double x, arma::uword) const
{
  return x;
}


/*
  Define log-linear model, i.e. the 'log' link of the Negative Binomial distribution, i.e., link function: g(mu) = log(mu)
  Observation transformation: h(y) = log(y + 1)
  Link transformation: h(psi) = psi
*/

class LogNegativeBinomial : public NegativeBinomial {
  protected:
    const double added_constant;
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
  public:
    // Configure the negative binomial family with a log link.
    // Dispersion may be shared or vary by location or time.
    // `constant` offsets observations before taking logs.
    // `copula_obj` optionally supplies dependence across locations.
    LogNegativeBinomial(const Rcpp::RObject &dispersion, double constant, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : NegativeBinomial(dispersion, true, false, copula_obj, "log"), added_constant(constant){};
    // Destroy the LogNegativeBinomial object.
    ~LogNegativeBinomial() = default;
};

// Map link value `x` to a mean with the log inverse link.
const double LogNegativeBinomial::inverse_link(const double x, arma::uword) const
{
  return exp(x);
}

// Map mean `x` to the link scale with the log link.
const double LogNegativeBinomial::link(const double x, arma::uword) const
{
  return std::log(x);
}


// Evaluate the log inverse-link slope at link value `x`.
const double LogNegativeBinomial::derivative_inverse_link(const double x, arma::uword) const
{
  return exp(x);
}


// Take the log of observed value `x` plus the configured offset for autoregression.
const double LogNegativeBinomial::observation_trafo(const double x, arma::uword) const
{
  return log(x + added_constant);
}


/*
  Define square root model, i.e. the 'sqrt' link of the Negative Binomial distribution, i.e., link function: g(mu) = sqrt(mu)
  Observation transformation: h(y) = 2.0 * sqrt(y + 3/8) Anscombe transformation (of Poisson case, as approximation) (Outdated, because caused problems)

  Link transformation: h(psi) = psi
*/

class SqrtNegativeBinomial : public NegativeBinomial {
  protected:
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
  public:
    // Configure the negative binomial family with a square-root link.
    // Dispersion may be shared or vary by location or time.
    // `copula_obj` optionally supplies dependence across locations.
    SqrtNegativeBinomial(const Rcpp::RObject &dispersion, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : NegativeBinomial(dispersion, true, true, copula_obj, "sqrt"){};
    // Destroy the SqrtNegativeBinomial object.
    ~SqrtNegativeBinomial() = default;
};

// Map link value `x` to a mean with the square-root inverse link.
const double SqrtNegativeBinomial::inverse_link(const double x, arma::uword) const
{
  return pow(x, 2);
}

// Map mean `x` to the link scale with the square-root link.
const double SqrtNegativeBinomial::link(const double x, arma::uword) const
{
  return std::sqrt(x);
}

// Evaluate the square-root inverse-link slope at link value `x`.
const double SqrtNegativeBinomial::derivative_inverse_link(const double x, arma::uword) const
{
  return 2 * x;
}

// Use the square root of observed count `x` for autoregression.
const double SqrtNegativeBinomial::observation_trafo(const double x, arma::uword) const
{
  // return std::sqrt(x + 3.0 / 8.0) * 2.0;
  return std::sqrt(x);
}


/*
  Define approximately linear model, i.e. the 'softplus' link of the Poisson distribution from the work of Jahn et al. (2023), but for Negative Binomial marginals,
  link function: g(mu) = log(1 + exp(mu/constant)) * constant
  Observation transformation: h(y) = y
  Link transformation: h(psi) = log(1 + exp(psi/constant)) * constant = mu
*/

class SoftPlusNegativeBinomial : public NegativeBinomial {
  protected:
    const double tuning_param;
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
    virtual const double link_trafo(const double x, arma::uword) const;
    virtual const double derivative_link_trafo(const double x, arma::uword) const;
  public:
    // Configure the negative binomial family with a softplus link.
    // Dispersion may be shared or vary by location or time.
    // `constant` controls link smoothing.
    // `copula_obj` optionally supplies dependence across locations.
    SoftPlusNegativeBinomial(const Rcpp::RObject &dispersion, double constant, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : NegativeBinomial(dispersion, false, false, copula_obj, "softplus"), tuning_param(constant){};
    // Destroy the SoftPlusNegativeBinomial object.
    ~SoftPlusNegativeBinomial() = default;
};


// Map link value `x` to a mean with the softplus inverse link.
const double SoftPlusNegativeBinomial::inverse_link(const double x, arma::uword) const
{
  return soft_links::softplus_mean(x, tuning_param);
}

// Map mean `x` to the link scale with the softplus link.
const double SoftPlusNegativeBinomial::link(const double x, arma::uword) const
{
  return soft_links::softplus_link(x, tuning_param);
}

// Evaluate the softplus inverse-link slope at link value `x`.
const double SoftPlusNegativeBinomial::derivative_inverse_link(const double x, arma::uword) const
{
  return soft_links::logistic(x / tuning_param);
}


// Use observed value `x` directly in autoregression.
const double SoftPlusNegativeBinomial::observation_trafo(const double x, arma::uword) const
{
  return x;
}

// Convert past link value `x` to a success probability for feedback via softplus.
const double SoftPlusNegativeBinomial::link_trafo(const double x, arma::uword) const
{
  return soft_links::softplus_mean(x, tuning_param);
}

// Evaluate the feedback transformation slope at link value `x`.
const double SoftPlusNegativeBinomial::derivative_link_trafo(const double x, arma::uword) const
{
  return soft_links::logistic(x / tuning_param);
}


/*
  Factory methods for Negative Binomial family
*/


// `family` supplies the R family settings, and `copula_obj` supplies spatial dependence.
NegativeBinomial* NegativeBinomial::create(const Rcpp::List &family, const Rcpp::Nullable<Rcpp::S4> &copula_obj)
{
  Rcpp::CharacterVector link = family["link"];
    Rcpp::RObject dispersion = family["dispersion"];
    if(link[0] == "log")
    {
      double constant = 1.0;
      if(family.containsElementNamed("const"))
      {
        Rcpp::NumericVector temp_const = family["const"];
        constant = temp_const[0];
      }
      return new LogNegativeBinomial(dispersion, constant, copula_obj);
    } 
    else if(link[0] == "identity") 
    {
      return new LinearNegativeBinomial(dispersion, copula_obj);
    } 
    else if(link[0] == "sqrt")
    {
      return new SqrtNegativeBinomial(dispersion, copula_obj);
    }
    else if(link[0] == "softplus") 
    {
      double constant = 1.0;
      if(family.containsElementNamed("const"))
      {
        Rcpp::NumericVector temp_const = family["const"];
        constant = temp_const[0];
      }
      return new SoftPlusNegativeBinomial(dispersion, constant, copula_obj);
    } 
    else 
    {
      throw std::invalid_argument("The desired link is currently not yet implemented.");
    }
}
