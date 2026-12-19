/*
-----------------------------------------------------------------------------
    File: family_quasibinomial.cpp
    Purpose: Implement quasi-binomial sampling and distribution calculations
    Author: Steffen Maletz
    Last modified: 2026-12-17
-----------------------------------------------------------------------------
*/

#include "glmstarma.h"
#include "family_distributions.h"
#include "soft_links.h"


/*
    Random number generators for Quasi-Binomial family
*/

namespace {
    // Check whether `dispersion` is valid for sampling with `n` trials.
    void check_sampling_dispersion(arma::uword n, double dispersion)
    {
        if (n == 1 && dispersion != 1.0) {
            Rcpp::stop("Quasi-binomial sampling with size 1 requires dispersion equal to 1.");
        }
        if (!std::isfinite(dispersion) || dispersion <= 0.0 || dispersion > n) {
            Rcpp::stop("Quasi-binomial sampling requires finite positive dispersion no greater than the number of trials.");
        }
    }
}

// Return time-constant dispersion by location, broadcasting a scalar to `locations` when needed.
arma::vec QuasiBinomial::constant_sampling_dispersion(arma::uword locations) const
{
    if (const_dispersion) {
        return arma::vec(locations, arma::fill::value(dispersion));
    }
    if (dispersion_matrix.n_cols != 1) {
        Rcpp::stop("Dispersion is not constant. Cannot generate new observations without new dispersion values.");
    }
    return dispersion_matrix.col(0);
}

// Draw independently across locations.
// `expectation` supplies the mean at each location.
const arma::vec QuasiBinomial::random_observation_independent(const arma::vec &expectation) const
{
    return random_observation_independent(expectation, constant_sampling_dispersion(expectation.n_elem));
}

// Draw with copula dependence across locations.
// `expectation` supplies the mean at each location.
const arma::vec QuasiBinomial::random_observation(const arma::vec &expectation) const
{
    return random_observation(expectation, constant_sampling_dispersion(expectation.n_elem));
}

// Draw independently across locations.
// `expectation` and `dispersion_` supply the means and dispersions by location.
const arma::vec QuasiBinomial::random_observation_independent(const arma::vec &expectation, const arma::vec &dispersion_) const
{
    for (arma::uword i = 0; i < expectation.n_elem; ++i) {
        check_sampling_dispersion(binomial::trial_count(n_upper, i), dispersion_(i));
    }
    arma::vec observations(expectation.n_elem);
    for (arma::uword i = 0; i < expectation.n_elem; ++i) {
        const auto n = binomial::trial_count(n_upper, i);
        observations(i) = rquasi(n, expectation(i) / n, dispersion_(i));
    }
    return observations;
}

// Draw with copula dependence across locations.
// `expectation` and `dispersion_` supply the means and dispersions by location.
const arma::vec QuasiBinomial::random_observation(const arma::vec &expectation, const arma::vec &dispersion_) const
{
    for (arma::uword i = 0; i < expectation.n_elem; ++i) {
        check_sampling_dispersion(binomial::trial_count(n_upper, i), dispersion_(i));
    }
    const auto n_max = arma::max(n_upper);
    if (n_max == 1) {
        const arma::vec uniforms = Rcpp::as<arma::vec>(this->copula_sample(1, this->copula_object));
        return arma::conv_to<arma::vec>::from(uniforms < expectation);
    }

    const auto buffer_size = checked_dimension_sum(n_max, 1, "Quasi-binomial copula buffer");
    checked_matrix_elements(expectation.n_elem, buffer_size, "Quasi-binomial copula buffer");
    arma::mat uniforms1(expectation.n_elem, buffer_size);
    arma::mat uniforms2(expectation.n_elem, n_max);
    for (arma::uword i = 0; i < uniforms1.n_cols; ++i) {
        uniforms1.col(i) = Rcpp::as<arma::vec>(this->copula_sample(1, this->copula_object));
    }
    uniforms1 = uniforms1.t();
    for (arma::uword i = 0; i < uniforms2.n_cols; ++i) {
        uniforms2.col(i) = Rcpp::as<arma::vec>(this->copula_sample(1, this->copula_object));
    }
    uniforms2 = uniforms2.t();

    arma::vec observations(expectation.n_elem);
    for (arma::uword i = 0; i < expectation.n_elem; ++i) {
        const auto n = binomial::trial_count(n_upper, i);
        observations(i) = rquasi_dependent(n, expectation(i) / n, dispersion_(i),
                                           uniforms1.col(i).head(n + 1), uniforms2.col(i).head(n));
    }
    return observations;
}


/*
  Quasi-Log-Likelihood for Quasi-Binomial family
*/

// `observation` is the response and `expectation` is its mean, with dispersion `dispersion_`.
// `row` identifies the trial count for this location.
const double QuasiBinomial::log_likelihood(const double &observation, const double &expectation, const double &dispersion_, arma::uword row) const 
{
    int n = binomial::trial_count(n_upper, row);
    double logL_sat = R::dbinom(observation, n, observation / n, true);
    double logL_fit = R::dbinom(observation, n, expectation / n, true);
    double logL_Q = logL_sat - (logL_sat - logL_fit) / dispersion_ - 0.5 * std::log(dispersion_);
    return logL_Q;
}


/*
  Residuals for Quasi-Binomial family
*/

// `observation` is the response and `expectation` is its fitted mean.
// `row` identifies the trial count for this location.
const double QuasiBinomial::deviance_residual(const double &observation, const double &expectation, arma::uword row) const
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
const double QuasiBinomial::pearson_residual(const double &observation, const double &expectation, arma::uword row) const
{
    int n = binomial::trial_count(n_upper, row);
    double p = expectation / n;
    return std::pow(observation - expectation, 2) / (n * p * (1.0 - p));
}


/*
  Additional methods for Quasi-Binomial family
*/

// Check that means in `x` are finite and within the trial-count bounds.
const bool QuasiBinomial::valid_expectation(const arma::mat &x) const
{
    return binomial::valid_expectation(x, n_upper);
}

// Check that each mean in `x` lies strictly between zero and the trial count.
bool QuasiBinomial::valid_fit_expectation(const arma::mat &x) const
{
    return binomial::valid_expectation(x, n_upper, false);
}


// Evaluate the quasi-binomial variance at means `expectations` and dispersions `dispersion_`.
const arma::mat QuasiBinomial::variance_fun(const arma::mat &expectations, const arma::mat &dispersion_) const
{
    arma::mat variance = binomial::variance(expectations, n_upper);
    variance %= dispersion_;
    return variance;
}



/*
    Define various link functions for the Quasi-Binomial family
*/


/*
  Define approximately linear model, i.e. the 'softclipping' link of the binomial distribution from the work of Jahn et al. (2023)
  Link function: g(mu) = log( (exp(mu/constant) - 1) / (1 - exp((mu - n)/constant)) ) * constant
  Observation transformation: h(y) = y
  Link transformation: h(psi) = log( (exp(psi/constant) - 1) / (1 - exp((psi - n)/constant)) ) * constant = mu
*/

class SoftClippingQuasiBinomial : public QuasiBinomial {
  protected:
    const double tuning_param;
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
    virtual const double link_trafo(const double x, arma::uword) const;
    virtual const double derivative_link_trafo(const double x, arma::uword) const;
  public:
    // Configure the quasi-binomial family with a softclipping link.
    // Dispersion may be shared or vary by location or time.
    // `n` supplies the shared or location-specific trial counts.
    // `constant` controls link smoothing.
    // `copula_obj` optionally supplies dependence across locations.
    SoftClippingQuasiBinomial(const Rcpp::RObject &dispersion, const arma::uvec &n, double constant, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : QuasiBinomial(n, dispersion, false, false, copula_obj, "softclipping"), tuning_param(constant){};
    // Destroy the SoftClippingQuasiBinomial object.
    virtual ~SoftClippingQuasiBinomial() = default;
};


// Map link value `x` to a mean with the softclipping inverse link.
// `row` identifies the trial count for this location.
const double SoftClippingQuasiBinomial::inverse_link(const double x, arma::uword row) const
{
    return soft_links::softclipping_mean(x, tuning_param, binomial::trial_count(n_upper, row));
}

// Map mean `x` to the link scale with the softclipping link.
// `row` identifies the trial count for this location.
const double SoftClippingQuasiBinomial::link(const double x, arma::uword row) const
{
    return soft_links::softclipping_link(x, tuning_param, binomial::trial_count(n_upper, row));
}

// Evaluate the softclipping inverse-link slope at link value `x`.
// `row` identifies the trial count for this location.
const double SoftClippingQuasiBinomial::derivative_inverse_link(const double x, arma::uword row) const
{
    return soft_links::softclipping_derivative(x, tuning_param, binomial::trial_count(n_upper, row));
}

// Divide observed count `x` by the trial count to obtain the autoregressive predictor.
// `row` identifies the trial count for this location.
const double SoftClippingQuasiBinomial::observation_trafo(const double x, arma::uword row) const
{
  double value = x / binomial::trial_count(n_upper, row);
  return value;
}


// Convert past link value `x` to a success probability for feedback via softclipping.
const double SoftClippingQuasiBinomial::link_trafo(const double x, arma::uword) const
{
    return soft_links::softclipping_mean(x, tuning_param);
}

// Evaluate the feedback transformation slope at link value `x`.
const double SoftClippingQuasiBinomial::derivative_link_trafo(const double x, arma::uword) const
{
    return soft_links::softclipping_derivative(x, tuning_param);
}


/*
  Define identity link for Quasi-Binomial family
  Might be problematic as it must be ensured that the expectation is always in [0, n]
  Probably only possible without covariates
  Link function: g(mu) = mu
  Observation transformation: h(y) = y
  Link transformation: h(psi) = psi
*/

class IdentityQuasiBinomial : public QuasiBinomial {
  protected:
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
  public:
    // Configure the quasi-binomial family with an identity link.
    // Dispersion may be shared or vary by location or time.
    // `n` supplies the shared or location-specific trial counts.
    // `copula_obj` optionally supplies dependence across locations.
    IdentityQuasiBinomial(const Rcpp::RObject dispersion, const arma::uvec &n, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : QuasiBinomial(n, dispersion, false, true, copula_obj, "identity"){};
    // Destroy the IdentityQuasiBinomial object.
    virtual ~IdentityQuasiBinomial() = default;
};


// Map link value `x` to a mean with the identity inverse link.
// `row` identifies the trial count for this location.
const double IdentityQuasiBinomial::inverse_link(const double x, arma::uword row) const
{
    double value = binomial::trial_count(n_upper, row) * x; // x is already in the range [0, 1]
    return value;
}

// Map mean `x` to the link scale with the identity link.
// `row` identifies the trial count for this location.
const double IdentityQuasiBinomial::link(const double x, arma::uword row) const
{
    double value = x / binomial::trial_count(n_upper, row);
    return value;
}

// Evaluate the identity inverse-link slope at link value `x`.
// `row` identifies the trial count for this location.
const double IdentityQuasiBinomial::derivative_inverse_link(const double x, arma::uword row) const
{
  double value = binomial::trial_count(n_upper, row);
  return value;
}

// Divide observed count `x` by the trial count to obtain the autoregressive predictor.
// `row` identifies the trial count for this location.
const double IdentityQuasiBinomial::observation_trafo(const double x, arma::uword row) const
{
    double value = x / binomial::trial_count(n_upper, row);
    return value;
}


/*
  Define logit link for Quasi-Binomial family
  Link function: g(mu) = logit(mu) = log(mu / (n - mu))
  Observation transformation: h(y) = y / n
  Link transformation: h(psi) = exp(psi) / (1 + exp(psi)) = mu / n
*/

class LogitQuasiBinomial : public QuasiBinomial {
  protected:
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
    virtual const double link_trafo(const double x, arma::uword) const;
    virtual const double derivative_link_trafo(const double x, arma::uword) const;
  public:
    // Configure the quasi-binomial family with a logit link.
    // Dispersion may be shared or vary by location or time.
    // `n` supplies the shared or location-specific trial counts.
    // `copula_obj` optionally supplies dependence across locations.
    LogitQuasiBinomial(const Rcpp::RObject dispersion, const arma::uvec &n, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : QuasiBinomial(n, dispersion, false, false, copula_obj, "logit"){};
    // Destroy the LogitQuasiBinomial object.
    virtual ~LogitQuasiBinomial() = default;
};

// Map link value `x` to a mean with the logit inverse link.
// `row` identifies the trial count for this location.
const double LogitQuasiBinomial::inverse_link(const double x, arma::uword row) const
{
  double value = binomial::trial_count(n_upper, row) / (1.0 + exp(-x));
  return value;
}

// Map mean `x` to the link scale with the logit link.
// `row` identifies the trial count for this location.
const double LogitQuasiBinomial::link(const double x, arma::uword row) const
{
  double p = x / binomial::trial_count(n_upper, row);
  double value = log(p / (1.0 - p));
  return value;
}

// Evaluate the logit inverse-link slope at link value `x`.
// `row` identifies the trial count for this location.
const double LogitQuasiBinomial::derivative_inverse_link(const double x, arma::uword row) const
{
  double value = binomial::trial_count(n_upper, row) / (1.0 + exp(-x));
  value *= 1.0 - 1.0 / (1 + exp(-x));
  return value;
}

// Convert past link value `x` to a success probability for feedback via logit.
const double LogitQuasiBinomial::link_trafo(const double x, arma::uword) const
{
  return 1.0 / (1.0 + exp(-x));
}

// Evaluate the feedback transformation slope at link value `x`.
const double LogitQuasiBinomial::derivative_link_trafo(const double x, arma::uword) const
{
  double value = 1.0 / (1.0 + exp(-x));
  value *= 1.0 - 1.0 / (1 + exp(-x));
  return value;
}



// Divide observed count `x` by the trial count to obtain the autoregressive predictor.
// `row` identifies the trial count for this location.
const double LogitQuasiBinomial::observation_trafo(const double x, arma::uword row) const
{
  double value = x / binomial::trial_count(n_upper, row);
  return value;
}


/*
  Define Probit link for Quasi-Binomial family
  Link function: g(mu) = Phi^{-1}(mu / n)
  Observation transformation: h(y) = y / n
  Link transformation: h(psi) = Phi(psi) = mu / n
*/

class ProbitQuasiBinomial : public QuasiBinomial {
  protected:
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
    virtual const double link_trafo(const double x, arma::uword) const;
    virtual const double derivative_link_trafo(const double x, arma::uword) const;
  public:
    // Configure the quasi-binomial family with a probit link.
    // Dispersion may be shared or vary by location or time.
    // `n` supplies the shared or location-specific trial counts.
    // `copula_obj` optionally supplies dependence across locations.
    ProbitQuasiBinomial(const Rcpp::RObject dispersion, const arma::uvec &n, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : QuasiBinomial(n, dispersion, false, false, copula_obj, "probit"){};
    // Destroy the ProbitQuasiBinomial object.
    virtual ~ProbitQuasiBinomial() = default;
};

// Map link value `x` to a mean with the probit inverse link.
// `row` identifies the trial count for this location.
const double ProbitQuasiBinomial::inverse_link(const double x, arma::uword row) const
{
    double value = binomial::trial_count(n_upper, row) * R::pnorm( x, 0.0, 1.0, true, false);
    return value;
}

// Map mean `x` to the link scale with the probit link.
// `row` identifies the trial count for this location.
const double ProbitQuasiBinomial::link(const double x, arma::uword row) const
{
    double value = R::qnorm( x / binomial::trial_count(n_upper, row), 0.0, 1.0, true, false);
    return value;
}

// Evaluate the probit inverse-link slope at link value `x`.
// `row` identifies the trial count for this location.
const double ProbitQuasiBinomial::derivative_inverse_link(const double x, arma::uword row) const
{
  double value = binomial::trial_count(n_upper, row) * R::dnorm( x, 0.0, 1.0, false);
  return value;
}

// Convert past link value `x` to a success probability for feedback via probit.
const double ProbitQuasiBinomial::link_trafo(const double x, arma::uword) const
{
    return R::pnorm( x, 0.0, 1.0, true, false);;
}

// Evaluate the feedback transformation slope at link value `x`.
const double ProbitQuasiBinomial::derivative_link_trafo(const double x, arma::uword) const
{
  return R::dnorm( x, 0.0, 1.0, false);
}



// Divide observed count `x` by the trial count to obtain the autoregressive predictor.
// `row` identifies the trial count for this location.
const double ProbitQuasiBinomial::observation_trafo(const double x, arma::uword row) const
{
  double value = x / binomial::trial_count(n_upper, row);
  return value;
}



/*
  Factory methods for Quasi-Binomial family
*/


// `family` supplies the R family settings, and `copula_obj` supplies spatial dependence.
QuasiBinomial* QuasiBinomial::create(const Rcpp::List &family, const Rcpp::Nullable<Rcpp::S4> &copula_obj)
{
  
  std::string link = Rcpp::as<std::string>(family["link"]);
  Rcpp::IntegerVector size = family["size"];
  arma::uvec n = Rcpp::as<arma::uvec>(size);
  Rcpp::RObject dispersion = family["dispersion"];
  if(link == "identity")
  {
    return new IdentityQuasiBinomial(dispersion, n, copula_obj);
  } else if(link == "softclipping")
  {
    Rcpp::NumericVector temp_const = family["const"];
    double constant = temp_const[0];
    return new SoftClippingQuasiBinomial(dispersion, n, constant, copula_obj);
  }
  else if(link == "logit")
  {
    return new LogitQuasiBinomial(dispersion, n, copula_obj);
  } else if(link == "probit")
  {
    return new ProbitQuasiBinomial(dispersion, n, copula_obj);
  } else {
    throw std::invalid_argument("The desired link is currently not yet implemented.");
  }
}
