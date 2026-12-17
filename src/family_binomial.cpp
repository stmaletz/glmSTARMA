/*
-----------------------------------------------------------------------------
    File: family_binomial.cpp
    Purpose: Implement binomial sampling, likelihood and link functions
    Author: Steffen Maletz
    Last modified: 2026-12-17
-----------------------------------------------------------------------------
*/

#include "glmstarma.h"
#include "family_distributions.h"
#include "soft_links.h"



/*
  Random number generators for Binomial family
  These either use functions from R's stats package or use inversion method on copula samples
*/

// `expectation` supplies the mean at each location.
const arma::vec Binomial::random_observation_independent(const arma::vec &expectation) const
{
  arma::vec observations(expectation.n_elem, arma::fill::zeros);
  unsigned int n;
  for(unsigned int i = 0; i < expectation.n_elem; i++)
  {
    n = n_upper.n_elem > 1 ? n_upper(i) : n_upper(0);
    observations(i) = Rcpp::as<double>(Rcpp::rbinom(1, n, expectation(i) / n));
  }
  return observations;
}

// Draw with copula dependence across locations.
// `expectation` supplies the mean at each location.
const arma::vec Binomial::random_observation(const arma::vec &expectation) const
{
    arma::vec observations(expectation.n_elem, arma::fill::zeros);
    arma::vec copula_values = Rcpp::as<arma::vec>(this->copula_sample(1, this->copula_object));
    unsigned int n;
    for(unsigned int i = 0; i < expectation.n_elem; i++)
    {
        n = n_upper.n_elem > 1 ? n_upper(i) : n_upper(0);
        observations(i) = R::qbinom(copula_values(i), n, expectation(i) / n, true, false);
    }
    return observations;
}

// Draw independently across locations.
// `expectation` supplies the means. Dispersion is fixed at one.
const arma::vec Binomial::random_observation_independent(const arma::vec &expectation, const arma::vec &dispersion_) const
{
  arma::vec observations(expectation.n_elem, arma::fill::zeros);
  unsigned int n;
  for(unsigned int i = 0; i < expectation.n_elem; i++)
  {
    n = n_upper.n_elem > 1 ? n_upper(i) : n_upper(0);
    observations(i) = Rcpp::as<double>(Rcpp::rbinom(1, n, expectation(i) / n));
  }
  return observations;
}

// Draw with copula dependence across locations.
// `expectation` supplies the means. Dispersion is fixed at one.
const arma::vec Binomial::random_observation(const arma::vec &expectation, const arma::vec &dispersion_) const
{
  arma::vec observations(expectation.n_elem, arma::fill::zeros);
  arma::vec copula_values = Rcpp::as<arma::vec>(this->copula_sample(1, this->copula_object));
  unsigned int n;
  for(unsigned int i = 0; i < expectation.n_elem; i++)
  {
      n = n_upper.n_elem > 1 ? n_upper(i) : n_upper(0);
      observations(i) = R::qbinom(copula_values(i), n, expectation(i) / n, true, false);
  }
  return observations;
}


/*
  Log-likelihood for Binomial family
*/

// `observation` is the response and `expectation` is its mean.
// `row` identifies the trial count for this location.
const double Binomial::log_likelihood(const double &observation, const double &expectation, const double &dispersion_, arma::uword row) const 
{
  const double n = binomial::trial_count(n_upper, row);
  return R::dbinom(observation, n, expectation / n, true);
}


/*
  Deviance and Pearson residuals for Binomial family
*/
// `observation` is the response and `expectation` is its fitted mean.
// `row` identifies the trial count for this location.
const double Binomial::deviance_residual(const double &observation, const double &expectation, arma::uword row) const
{
    int n = binomial::trial_count(n_upper, row);
    if(observation <= 0.0)
    {
        return 2.0 * n * std::log(n / (n - expectation));
    } else if(observation >= n)
    {
        return 2.0 * n * std::log(n / expectation);
    } else {
        return 2.0 * (observation * std::log(observation / expectation) + (n - observation) * std::log((n - observation) / (n - expectation)));
    }
}

// Compute the squared Pearson residual before applying dispersion.
// `observation` is the response and `expectation` is its fitted mean.
// `row` identifies the trial count for this location.
const double Binomial::pearson_residual(const double &observation, const double &expectation, arma::uword row) const
{
    int n = binomial::trial_count(n_upper, row);
    double p = expectation / n;
    return std::pow(observation - expectation, 2) / (n * p * (1.0 - p));
}

/*
  Additional methods for Binomial family
*/

// Check that means in `x` are finite and within the trial-count bounds.
const bool Binomial::valid_expectation(const arma::mat &x) const
{
    return binomial::valid_expectation(x, n_upper);
}

// Check that each mean in `x` lies strictly between zero and the trial count.
bool Binomial::valid_fit_expectation(const arma::mat &x) const
{
    return binomial::valid_expectation(x, n_upper, false);
}

// Evaluate the binomial variance at `expectations` with unit dispersion.
const arma::mat Binomial::variance_fun(const arma::mat &expectations, const arma::mat &dispersion_) const
{
    return binomial::variance(expectations, n_upper);
}


/*
  Define various link functions for Binomial family
*/

/*
  Define approximately linear model, i.e. the 'softclipping' link of the Binomial distribution from the work of Jahn et al. (2023)
  link function: g(mu) = log( (1 + exp(mu/constant)) / (1 + exp((mu - n)/constant)) ) * constant
  Observation transformation: h(y) = y/n
  Link transformation: h(psi) = (1 + exp(psi/constant)) / (1 + exp((psi - n)/constant)) * constant = mu
*/

class SoftClippingBinomial : public Binomial {
  protected:
    const double tuning_param;
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
    virtual const double link_trafo(const double x, arma::uword) const;
    virtual const double derivative_link_trafo(const double x, arma::uword) const;
  public:
    // Configure the binomial family with a softclipping link.
    // `n` supplies the shared or location-specific trial counts.
    // `constant` controls link smoothing.
    // `copula_obj` optionally supplies dependence across locations.
    SoftClippingBinomial(const arma::uvec &n, double constant, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : Binomial(n, false, false, copula_obj, "softclipping"), tuning_param(constant){};
    // Destroy the SoftClippingBinomial object.
    virtual ~SoftClippingBinomial() = default;
};


// Map link value `x` to a mean with the softclipping inverse link.
// `row` identifies the trial count for this location.
const double SoftClippingBinomial::inverse_link(const double x, arma::uword row) const
{
    return soft_links::softclipping_mean(x, tuning_param, binomial::trial_count(n_upper, row));
}

// Map mean `x` to the link scale with the softclipping link.
// `row` identifies the trial count for this location.
const double SoftClippingBinomial::link(const double x, arma::uword row) const
{
    return soft_links::softclipping_link(x, tuning_param, binomial::trial_count(n_upper, row));
}

// Evaluate the softclipping inverse-link slope at link value `x`.
// `row` identifies the trial count for this location.
const double SoftClippingBinomial::derivative_inverse_link(const double x, arma::uword row) const
{
    return soft_links::softclipping_derivative(x, tuning_param, binomial::trial_count(n_upper, row));
}

// Divide observed count `x` by the trial count to obtain the autoregressive predictor.
// `row` identifies the trial count for this location.
const double SoftClippingBinomial::observation_trafo(const double x, arma::uword row) const
{
  double value = x / binomial::trial_count(n_upper, row);
  return value;
}


// Convert past link value `x` to a success probability for feedback via softclipping.
const double SoftClippingBinomial::link_trafo(const double x, arma::uword) const
{
    return soft_links::softclipping_mean(x, tuning_param);
}

// Evaluate the feedback transformation slope at link value `x`.
const double SoftClippingBinomial::derivative_link_trafo(const double x, arma::uword) const
{
    return soft_links::softclipping_derivative(x, tuning_param);
}


/*
  Implementation of the Identity link for the Binomial family, i.e., g(mu) = mu
  Observation transformation: h(y) = y/n
  Link transformation: h(psi) = psi
*/


class IdentityBinomial : public Binomial {
  protected:
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
  public:
    // Configure the binomial family with an identity link.
    // `n` supplies the shared or location-specific trial counts.
    // `copula_obj` optionally supplies dependence across locations.
    IdentityBinomial(const arma::uvec &n, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : Binomial(n, false, true, copula_obj, "identity"){};
    // Destroy the IdentityBinomial object.
    virtual ~IdentityBinomial() = default;
};


// Map link value `x` to a mean with the identity inverse link.
// `row` identifies the trial count for this location.
const double IdentityBinomial::inverse_link(const double x, arma::uword row) const
{
    double value = binomial::trial_count(n_upper, row) * x; // x is already in the range [0, 1]
    return value;
}

// Map mean `x` to the link scale with the identity link.
// `row` identifies the trial count for this location.
const double IdentityBinomial::link(const double x, arma::uword row) const
{
    double value = x / binomial::trial_count(n_upper, row);
    return value;
}

// Evaluate the identity inverse-link slope at link value `x`.
// `row` identifies the trial count for this location.
const double IdentityBinomial::derivative_inverse_link(const double x, arma::uword row) const
{
  double value = binomial::trial_count(n_upper, row);
  return value;
}

// Divide observed count `x` by the trial count to obtain the autoregressive predictor.
// `row` identifies the trial count for this location.
const double IdentityBinomial::observation_trafo(const double x, arma::uword row) const
{
    double value = x / binomial::trial_count(n_upper, row);
    return value;
}


/*
  Implementation of the Logit link for the Binomial family, i.e. g(mu) = log(mu / (n - mu))
  Observation transformation: h(y) = y/n
  Link transformation: h(psi) = exp(psi) / (1 + exp(psi)) = mu/n
*/

class LogitBinomial : public Binomial {
  protected:
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
    virtual const double link_trafo(const double x, arma::uword) const;
    virtual const double derivative_link_trafo(const double x, arma::uword) const;
  public:
    // Configure the binomial family with a logit link.
    // `n` supplies the shared or location-specific trial counts.
    // `copula_obj` optionally supplies dependence across locations.
    LogitBinomial(const arma::uvec &n, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : Binomial(n, false, false, copula_obj, "logit"){};
    // Destroy the LogitBinomial object.
    virtual ~LogitBinomial() = default;
};

// Map link value `x` to a mean with the logit inverse link.
// `row` identifies the trial count for this location.
const double LogitBinomial::inverse_link(const double x, arma::uword row) const
{
  double value = binomial::trial_count(n_upper, row) / (1.0 + exp(-x));
  return value;
}

// Map mean `x` to the link scale with the logit link.
// `row` identifies the trial count for this location.
const double LogitBinomial::link(const double x, arma::uword row) const
{
  double p = x / binomial::trial_count(n_upper, row);
  double value = log(p / (1.0 - p));
  return value;
}

// Evaluate the logit inverse-link slope at link value `x`.
// `row` identifies the trial count for this location.
const double LogitBinomial::derivative_inverse_link(const double x, arma::uword row) const
{
  double value = binomial::trial_count(n_upper, row) / (1.0 + exp(-x));
  value *= 1.0 - 1.0 / (1 + exp(-x));
  return value;
}

// Convert past link value `x` to a success probability for feedback via logit.
const double LogitBinomial::link_trafo(const double x, arma::uword) const
{
  return 1.0 / (1.0 + exp(-x));
}

// Evaluate the feedback transformation slope at link value `x`.
const double LogitBinomial::derivative_link_trafo(const double x, arma::uword) const
{
  double value = 1.0 / (1.0 + exp(-x));
  value *= 1.0 - 1.0 / (1 + exp(-x));
  return value;
}




// Divide observed count `x` by the trial count to obtain the autoregressive predictor.
// `row` identifies the trial count for this location.
const double LogitBinomial::observation_trafo(const double x, arma::uword row) const
{
  double value = x / binomial::trial_count(n_upper, row);
  return value;
}


/*
  Implementation of the Probit link for the Binomial family, i.e., g(mu) = Phi^{-1}(mu/n)
  Observation transformation: h(y) = y/n
  Link transformation: h(psi) = Phi(psi) = mu/n
*/


class ProbitBinomial : public Binomial {
  protected:
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
    virtual const double link_trafo(const double x, arma::uword) const;
    virtual const double derivative_link_trafo(const double x, arma::uword) const;
  public:
    // Configure the binomial family with a probit link.
    // `n` supplies the shared or location-specific trial counts.
    // `copula_obj` optionally supplies dependence across locations.
    ProbitBinomial(const arma::uvec &n, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : Binomial(n, false, false, copula_obj, "probit"){};
    // Destroy the ProbitBinomial object.
    virtual ~ProbitBinomial() = default;
};

// Map link value `x` to a mean with the probit inverse link.
// `row` identifies the trial count for this location.
const double ProbitBinomial::inverse_link(const double x, arma::uword row) const
{
    double value = binomial::trial_count(n_upper, row) * R::pnorm( x, 0.0, 1.0, true, false);
    return value;
}

// Map mean `x` to the link scale with the probit link.
// `row` identifies the trial count for this location.
const double ProbitBinomial::link(const double x, arma::uword row) const
{
    double value = R::qnorm( x / binomial::trial_count(n_upper, row), 0.0, 1.0, true, false);
    return value;
}

// Evaluate the probit inverse-link slope at link value `x`.
// `row` identifies the trial count for this location.
const double ProbitBinomial::derivative_inverse_link(const double x, arma::uword row) const
{
  double value = binomial::trial_count(n_upper, row) * R::dnorm( x, 0.0, 1.0, false);
  return value;
}

// Convert past link value `x` to a success probability for feedback via probit.
const double ProbitBinomial::link_trafo(const double x, arma::uword) const
{
    return R::pnorm( x, 0.0, 1.0, true, false);;
}

// Evaluate the feedback transformation slope at link value `x`.
const double ProbitBinomial::derivative_link_trafo(const double x, arma::uword) const
{
  return R::dnorm( x, 0.0, 1.0, false);
}




// Divide observed count `x` by the trial count to obtain the autoregressive predictor.
// `row` identifies the trial count for this location.
const double ProbitBinomial::observation_trafo(const double x, arma::uword row) const
{
  double value = x / binomial::trial_count(n_upper, row);
  return value;
}



/*
  Factory methods for Binomial family
*/


// `family` supplies the R family settings, and `copula_obj` supplies spatial dependence.
Binomial* Binomial::create(const Rcpp::List &family, const Rcpp::Nullable<Rcpp::S4> &copula_obj)
{
  std::string link = Rcpp::as<std::string>(family["link"]);
  Rcpp::IntegerVector size = family["size"];
  arma::uvec n = Rcpp::as<arma::uvec>(size);
  if(link == "identity")
  {
    return new IdentityBinomial(n, copula_obj);
  } else if(link == "softclipping")
  {
    Rcpp::NumericVector temp_const = family["const"];
    double constant = temp_const[0];
    return new SoftClippingBinomial(n, constant, copula_obj);
  }
  else if(link == "logit")
  {
    return new LogitBinomial(n, copula_obj);
  } else if(link == "probit")
  {
    return new ProbitBinomial(n, copula_obj);
  } else {
    throw std::invalid_argument("The desired link is currently not yet implemented.");
  }
}
