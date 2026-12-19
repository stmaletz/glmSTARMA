/*
-----------------------------------------------------------------------------
    File: family_inverse_gauss.cpp
    Purpose: Implement inverse Gaussian sampling, likelihood and link functions
    Author: Steffen Maletz
    Last modified: 2026-12-17
-----------------------------------------------------------------------------
*/

#include "glmstarma.h"
#include "family_distributions.h"


/*
  Random number generators for Inverse Gaussian family
  These implement the Michael, Schucany and Haas (1976) method,
  which is applied used with contemporary independent samples 
    or to samples where contemporaneous dependence is generated via a copula.
  See also:
  https://en.wikipedia.org/wiki/Inverse_Gaussian_distribution
  Michael, John R.; Schucany, William R.; Haas, Roy W. (1976), "Generating Random Variates Using Transformations with Multiple Roots", 
    The American Statistician, 30 (2): 88–90, doi:10.1080/00031305.1976.10479147, JSTOR 2683801
  dispersion parameter is inverse of second parameter in Wikipedia notation
*/

namespace {
    // Return time-constant dispersion by location for simulation.
    // `constant` broadcasts scalar `dispersion` to `locations`. Otherwise, use the single column of
    // `dispersion_matrix`.
    arma::vec fixed_sampling_dispersion(bool constant, const double &dispersion,
                                        const arma::mat &dispersion_matrix, arma::uword locations)
    {
        if (constant) {
            return arma::vec(locations, arma::fill::value(dispersion));
        }
        if (dispersion_matrix.n_cols != 1) {
            Rcpp::stop("Dispersion is not constant. Cannot generate new observations without new dispersion values.");
        }
        return dispersion_matrix.col(0);
    }

    // Draw an inverse Gaussian value with the specified `mean` and `dispersion`.
    // `normal` is a standard normal input and `uniform` selects between the two roots.
    double inverse_gaussian_draw(double mean, double dispersion, double normal, double uniform)
    {
        if (!std::isfinite(dispersion) || dispersion <= 0.0) {
            Rcpp::stop("Inverse Gaussian sampling requires finite positive dispersion.");
        }

        const double mean_root = std::sqrt(mean);
        const double dispersion_root = std::sqrt(dispersion);
        const double abs_normal = std::abs(normal);
        const double scale = (mean_root * dispersion_root) * (0.5 * abs_normal);
        double ratio;
        if (scale <= 1.0) {
            ratio = 1.0 / (std::hypot(1.0, scale) + scale);
        } else {
            const double reciprocal = std::isfinite(scale) ? 1.0 / scale :
                ((2.0 / mean_root) / dispersion_root) / abs_normal;
            ratio = reciprocal / (std::hypot(1.0, reciprocal) + 1.0);
        }

        // The roots are mean * ratio^2 and mean / ratio^2. Compare the
        // acceptance probability without rounding 1 / (1 + ratio^2) to 1.
        const bool choose_smaller = uniform <= 0.5 || std::sqrt((1.0 - uniform) / uniform) >= ratio;
        const double sample = choose_smaller ? (mean * ratio) * ratio : (mean / ratio) / ratio;
        if (!std::isfinite(sample) || sample <= 0.0) {
            Rcpp::stop("Inverse Gaussian sample is outside the representable positive range.");
        }
        return sample;
    }

    // Draw inverse Gaussian values from location means `expectation` and dispersions `dispersion`.
    // `normals` and `uniforms` supply the random inputs by location.
    arma::vec inverse_gaussian_draws(const arma::vec &expectation, const arma::vec &dispersion,
                                    const arma::vec &normals, const arma::vec &uniforms)
    {
        arma::vec observations(expectation.n_elem);
        for (arma::uword i = 0; i < observations.n_elem; ++i) {
            observations(i) = inverse_gaussian_draw(expectation(i), dispersion(i), normals(i), uniforms(i));
        }
        return observations;
    }
}

// Draw independently across locations.
// `expectation` supplies the mean at each location.
const arma::vec InverseGauss::random_observation_independent(const arma::vec &expectation) const
{
    return random_observation_independent(expectation, fixed_sampling_dispersion(
        const_dispersion, dispersion, dispersion_matrix, expectation.n_elem));
}

// Draw with copula dependence across locations.
// `expectation` supplies the mean at each location.
const arma::vec InverseGauss::random_observation(const arma::vec &expectation) const
{
    return random_observation(expectation, fixed_sampling_dispersion(
        const_dispersion, dispersion, dispersion_matrix, expectation.n_elem));
}

// Draw independently across locations.
// `expectation` and `dispersion_` supply the means and dispersions by location.
const arma::vec InverseGauss::random_observation_independent(const arma::vec &expectation, const arma::vec &dispersion_) const
{
    const arma::vec normals(expectation.n_elem, arma::fill::randn);
    const arma::vec uniforms(expectation.n_elem, arma::fill::randu);
    return inverse_gaussian_draws(expectation, dispersion_, normals, uniforms);
}

// Draw with copula dependence across locations.
// `expectation` and `dispersion_` supply the means and dispersions by location.
const arma::vec InverseGauss::random_observation(const arma::vec &expectation, const arma::vec &dispersion_) const
{
    const arma::vec uniforms = Rcpp::as<arma::vec>(this->copula_sample(1, this->copula_object));
    const arma::vec normals(expectation.n_elem, arma::fill::randn);
    return inverse_gaussian_draws(expectation, dispersion_, normals, uniforms);
}

/*
  Log-likelihood for Inverse Gaussian family
*/

// `observation` is the response and `expectation` is its mean, with dispersion `dispersion_`.
const double InverseGauss::log_likelihood(const double &observation, const double &expectation, const double &dispersion_, arma::uword) const 
{
    double value = - (observation - expectation) * (observation - expectation) / (2.0 * expectation * expectation * observation * dispersion_);
    value -= 0.5 * std::log(2 * arma::datum::pi * dispersion_ * observation * observation * observation);
    return value;
}

/*
    Deviance and Pearson residuals for Inverse Gaussian family
*/

// `observation` is the response and `expectation` is its fitted mean.
const double InverseGauss::deviance_residual(const double &observation, const double &expectation, arma::uword) const
{
    return std::pow(observation - expectation, 2) / (std::pow(expectation, 2) * observation);  
}

// Compute the squared Pearson residual before applying dispersion.
// `observation` is the response and `expectation` is its fitted mean.
const double InverseGauss::pearson_residual(const double &observation, const double &expectation, arma::uword) const
{
    return std::pow(observation - expectation, 2) / std::pow(expectation, 3);
}


/*
  Additonal methods for Inverse Gaussian family
*/

// Check that all candidate means in `x` are finite and strictly positive.
const bool InverseGauss::valid_expectation(const arma::mat &x) const 
{
  return x.is_finite() && arma::all(arma::vectorise(x) > 0.0);
}

// Evaluate the inverse Gaussian variance at means `expectations` and dispersions `dispersion_`.
const arma::mat InverseGauss::variance_fun(const arma::mat &expectations, const arma::mat &dispersion_) const
{
    return (expectations % expectations % expectations) % dispersion_;
}

/*
  Define various link functions for Inverse Gaussian family
*/


/*
    Define model with natural link, i.e., link function: g(mu) = 1/mu^2
    Observation transformation: h(y) = 1/y^2
    Link transformation: h(psi) = psi
*/

class NaturalInverseGauss : public InverseGauss {
  protected:
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
  public:
    // Configure the inverse Gaussian family with an inverse-squared link.
    // Dispersion may be shared or vary by location or time.
    // `copula_obj` optionally supplies dependence across locations.
    NaturalInverseGauss(const Rcpp::RObject &dispersion, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : InverseGauss(dispersion, true, true, copula_obj, "1/mu^2"){};
    // Destroy the NaturalInverseGauss object.
    ~NaturalInverseGauss() = default;
};


// Map link value `x` to a mean with the inverse-squared inverse link.
const double NaturalInverseGauss::inverse_link(const double x, arma::uword) const
{
  return 1.0 / std::sqrt(x);
}

// Map mean `x` to the link scale with the inverse-squared link.
const double NaturalInverseGauss::link(const double x, arma::uword) const
{
  return 1.0 / (x * x);
}

// Evaluate the inverse-squared inverse-link slope at link value `x`.
const double NaturalInverseGauss::derivative_inverse_link(const double x, arma::uword) const
{
  return -0.5 / (x * std::sqrt(x));
}


// Use the reciprocal square of observed value `x` for autoregression.
const double NaturalInverseGauss::observation_trafo(const double x, arma::uword) const
{
  return 1.0 / (x * x);
}


/*
    Define inverse link, i.e., link function: g(mu) = 1/mu
    Observation transformation: h(y) = 1/y
    Link transformation: h(psi) = psi
*/

class InverseInverseGauss : public InverseGauss {
  protected:
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
  public:
    // Configure the inverse Gaussian family with a reciprocal link.
    // Dispersion may be shared or vary by location or time.
    // `copula_obj` optionally supplies dependence across locations.
    InverseInverseGauss(const Rcpp::RObject &dispersion, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : InverseGauss(dispersion, true, true, copula_obj, "inverse"){};
    // Destroy the InverseInverseGauss object.
    ~InverseInverseGauss() = default;
};



// Map link value `x` to a mean with the reciprocal inverse link.
const double InverseInverseGauss::inverse_link(const double x, arma::uword) const
{
  return 1.0 / x;
}

// Map mean `x` to the link scale with the reciprocal link.
const double InverseInverseGauss::link(const double x, arma::uword) const
{
  return 1.0 / x;
}

// Evaluate the reciprocal inverse-link slope at link value `x`.
const double InverseInverseGauss::derivative_inverse_link(const double x, arma::uword) const
{
  return -1.0 / (x * x);
}


// Use the reciprocal of observed value `x` for autoregression.
const double InverseInverseGauss::observation_trafo(const double x, arma::uword) const
{
  return 1.0 / x;
}


/*
    Define identity link, i.e., link function: g(mu) = mu
    Observation transformation: h(y) = y
    Link transformation: h(psi) = psi
*/

class LinearInverseGauss : public InverseGauss {
  protected:
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
  public:
    // Configure the inverse Gaussian family with an identity link.
    // Dispersion may be shared or vary by location or time.
    // `copula_obj` optionally supplies dependence across locations.
    LinearInverseGauss(const Rcpp::RObject &dispersion, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : InverseGauss(dispersion, true, true, copula_obj, "identity"){};
    // Destroy the LinearInverseGauss object.
    ~LinearInverseGauss() = default;
};

// Map link value `x` to a mean with the identity inverse link.
const double LinearInverseGauss::inverse_link(const double x, arma::uword) const
{
  return x;
}

// Map mean `x` to the link scale with the identity link.
const double LinearInverseGauss::link(const double x, arma::uword) const
{
  return x;
}

// Evaluate the identity inverse-link slope at link value `x`.
const double LinearInverseGauss::derivative_inverse_link(const double x, arma::uword) const
{
  return 1.0;
}


// Use observed value `x` directly in autoregression.
const double LinearInverseGauss::observation_trafo(const double x, arma::uword) const
{
  return x;
}


/*
    Define log link, i.e., link function: g(mu) = log(mu)
    Observation transformation: h(y) = log(y)
    Link transformation: h(psi) = psi
*/

class LogInverseGauss : public InverseGauss {
  protected:
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
  public:
    // Configure the inverse Gaussian family with a log link.
    // Dispersion may be shared or vary by location or time.
    // `copula_obj` optionally supplies dependence across locations.
    LogInverseGauss(const Rcpp::RObject &dispersion, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : InverseGauss(dispersion, true, false, copula_obj, "log"){};
    // Destroy the LogInverseGauss object.
    ~LogInverseGauss() = default;
};

// Map link value `x` to a mean with the log inverse link.
const double LogInverseGauss::inverse_link(const double x, arma::uword) const
{
  return exp(x);
}

// Map mean `x` to the link scale with the log link.
const double LogInverseGauss::link(const double x, arma::uword) const
{
  return std::log(x);
}

// Evaluate the log inverse-link slope at link value `x`.
const double LogInverseGauss::derivative_inverse_link(const double x, arma::uword) const
{
  return exp(x);
}


// Use the log of observed value `x` for autoregression.
const double LogInverseGauss::observation_trafo(const double x, arma::uword) const
{
  return log(x);
}


/*
    InverseGauss factory methods
*/

// `family` supplies the R family settings, and `copula_obj` supplies spatial dependence.
InverseGauss* InverseGauss::create(const Rcpp::List &family, const Rcpp::Nullable<Rcpp::S4> &copula_obj)
{
  std::string link = Rcpp::as<std::string>(family["link"]);
  Rcpp::RObject dispersion = family["dispersion"];
  if(link == "log")
  {
    return new LogInverseGauss(dispersion, copula_obj);
  } 
  else if(link == "identity") 
  {
    return new LinearInverseGauss(dispersion, copula_obj);
  } 
  else if(link == "inverse") 
  {
    return new InverseInverseGauss(dispersion, copula_obj);
  }
  else if(link == "1/mu^2") 
  {
    return new NaturalInverseGauss(dispersion, copula_obj);
  } 
  else
  {
    throw std::invalid_argument("The desired link is currently not yet implemented.");
  }
}
