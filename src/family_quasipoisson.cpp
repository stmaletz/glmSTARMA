/*
-----------------------------------------------------------------------------
    File: family_quasipoisson.cpp
    Purpose: Implement quasi-Poisson sampling and distribution calculations
    Author: Steffen Maletz
    Last modified: 2026-12-17
-----------------------------------------------------------------------------
*/

#include "glmstarma.h"
#include "family_distributions.h"
#include "soft_links.h"
#include <limits>

namespace {
    constexpr int max_inversion_count = 1000000;

    // Evaluate generalized Poisson log mass for `count` with rate `theta` and shape `lambda`.
    double generalized_poisson_log_mass(int count, double theta, double lambda)
    {
        if(count == 0) {
            return -theta;
        }
        const double rate = std::fma(lambda, count, theta);
        if(rate <= 0.0) {
            return R_NegInf;
        }
        return R::dpois(count, rate, true) + std::log(theta) - std::log(rate);
    }

    struct FiniteSupport {
        int last_count;
        double log_total;
    };

    // Sum the finite-support generalized Poisson mass and find its last relevant count.
    // `theta` and `lambda` set the distribution, and `u` determines the tail tolerance.
    FiniteSupport normalize_finite_support(double theta, double lambda, double u)
    {
        double previous_log_mass = -theta;
        double log_total = previous_log_mass;
        const double relative_log_tolerance =
            std::log(std::numeric_limits<double>::epsilon()) + std::log1p(-u);
        for(int count = 1; count <= max_inversion_count; count++) {
            if(count % 4096 == 0) {
                Rcpp::checkUserInterrupt();
            }
            const double log_mass = generalized_poisson_log_mass(count, theta, lambda);
            if(log_mass == R_NegInf) {
                return {count - 1, log_total};
            }
            log_total = R::logspace_add(log_total, log_mass);
            // For lambda < 0 the positive-count masses are log-concave, so the
            // current ratio bounds all subsequent ratios in the descending tail.
            if(count >= 2 && log_mass < previous_log_mass) {
                const double log_ratio = log_mass - previous_log_mass;
                const double log_tail_bound = log_mass + log_ratio - std::log(-std::expm1(log_ratio));
                if(log_tail_bound - log_total < relative_log_tolerance) {
                    return {count, log_total};
                }
            }
            previous_log_mass = log_mass;
        }
        Rcpp::stop("Could not normalize the generalized Poisson distribution within 1000000 counts.");
    }

    // Invert probability `u` for generalized Poisson mean `mu` and dispersion `phi`.
    // `chop_down` subtracts mass from the target probability instead of accumulating it.
    int generalized_poisson_quantile(double mu, double phi, double u, bool chop_down)
    {
        if(!std::isfinite(mu) || mu < 0.0 || !std::isfinite(phi) || phi <= 0.0 ||
           !std::isfinite(u) || u < 0.0 || u > 1.0) {
            Rcpp::stop("Invalid mean, dispersion, or probability for generalized Poisson inversion.");
        }
        if(mu == 0.0 || u == 0.0) {
            return 0;
        }
        if(phi == 1.0) {
            const double count = R::qpois(u, mu, true, false);
            if(!std::isfinite(count) || count > std::numeric_limits<int>::max()) {
                Rcpp::stop("The Poisson quantile is outside the supported integer range.");
            }
            return static_cast<int>(count);
        }
        if(u == 1.0 && phi > 1.0) {
            Rcpp::stop("The generalized Poisson quantile at probability one is infinite.");
        }

        const double root_phi = std::sqrt(phi);
        const double theta = mu / root_phi;
        const double lambda = ((phi - 1.0) / (root_phi + 1.0)) / root_phi;
        if(!std::isfinite(theta)) {
            Rcpp::stop("The generalized Poisson rate is outside the supported numeric range.");
        }
        if(theta == 0.0) {
            return 0;
        }

        const bool finite_support = phi < 1.0;
        const FiniteSupport support = finite_support ?
            normalize_finite_support(theta, lambda, u) : FiniteSupport{max_inversion_count, 0.0};
        if(u == 1.0) {
            return support.last_count;
        }
        const double log_target = std::log(u) + support.log_total;
        double log_probability = chop_down ? log_target : R_NegInf;
        double previous_log_mass = R_NegInf;
        for(int count = 0; count <= support.last_count; count++) {
            if(count > 0 && count % 4096 == 0) {
                Rcpp::checkUserInterrupt();
            }
            const double log_mass = generalized_poisson_log_mass(count, theta, lambda);
            if(chop_down && log_mass >= log_probability) {
                return count;
            }
            const double updated = chop_down ? R::logspace_sub(log_probability, log_mass) :
                                               R::logspace_add(log_probability, log_mass);
            if(!chop_down && updated >= log_target) {
                return count;
            }
            if(!finite_support && count >= mu && log_mass < previous_log_mass &&
               updated == log_probability) {
                Rcpp::stop("Could not resolve the generalized Poisson quantile at numeric precision.");
            }
            log_probability = updated;
            previous_log_mass = log_mass;
        }
        if(finite_support) {
            // The normalized probability can round to the total mass at the endpoint.
            return support.last_count;
        }
        Rcpp::stop("Could not resolve the generalized Poisson quantile within 1000000 counts.");
    }
}

// Use chop-down inversion for uniform probability `u`, mean `mu`, and dispersion `phi`.
int QuasiPoisson::rgpoisson_chop_down(const double &mu, const double &phi, const double &u) const
{
    return generalized_poisson_quantile(mu, phi, u, true);
}

// Use build-up inversion for uniform probability `u`, mean `mu`, and dispersion `phi`.
int QuasiPoisson::rgpoisson_build_up(const double &mu, const double &phi, const double &u) const
{
    return generalized_poisson_quantile(mu, phi, u, false);
}


/*
    Random number generators for Quasi-Poisson familys
*/

// `expectation` supplies the mean at each location.
const arma::vec QuasiPoisson::random_observation_independent(const arma::vec &expectation) const
{
    if(!this->const_dispersion && dispersion_matrix.n_cols != 1)
    {
      Rcpp::stop("Dispersion is not constant. Cannot generate new observations without new dispersion values.");
    }  
    arma::vec observations(expectation.n_elem, arma::fill::zeros);
    arma::vec uniforms(expectation.n_elem, arma::fill::randu);
    double disp;
    for(unsigned int i = 0; i < expectation.n_elem; i++)
    {
        disp = this->const_dispersion ? this->dispersion : this->dispersion_matrix(i, 0);
        observations(i) = (this->*random_generator)(expectation(i), disp, uniforms(i));
    }
    return observations;
}

// Draw with copula dependence across locations.
// `expectation` supplies the mean at each location.
const arma::vec QuasiPoisson::random_observation(const arma::vec &expectation) const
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
        disp = this->const_dispersion ? this->dispersion : this->dispersion_matrix(i, 0);
        observations(i) = (this->*random_generator)(expectation(i), disp, copula_values(i));
    }
    return observations;
}

// Draw independently across locations.
// `expectation` and `dispersion_` supply the means and dispersions by location.
const arma::vec QuasiPoisson::random_observation_independent(const arma::vec &expectation, const arma::vec &dispersion_) const
{
    arma::vec observations(expectation.n_elem, arma::fill::zeros);
    arma::vec uniforms(expectation.n_elem, arma::fill::randu);
    for(unsigned int i = 0; i < expectation.n_elem; i++)
    {
        observations(i) = (this->*random_generator)(expectation(i), dispersion_(i), uniforms(i));
    }
    return observations;
}


// Draw with copula dependence across locations.
// `expectation` and `dispersion_` supply the means and dispersions by location.
const arma::vec QuasiPoisson::random_observation(const arma::vec &expectation, const arma::vec &dispersion_) const
{
    arma::vec observations(expectation.n_elem, arma::fill::zeros);
    arma::vec copula_values(expectation.n_elem);
    copula_values = Rcpp::as<arma::vec>(this->copula_sample(1, this->copula_object));
    for(unsigned int i = 0; i < expectation.n_elem; i++)
    {
        observations(i) = (this->*random_generator)(expectation(i), dispersion_(i), copula_values(i));
    }
    return observations;
}


/*
  Quasi-Log-Likelihood for Quasi-Poisson family
*/


// `observation` is the response and `expectation` is its mean, with dispersion `dispersion_`.
const double QuasiPoisson::log_likelihood(const double &observation, const double &expectation, const double &dispersion_, arma::uword) const 
{
    double value = std::log(dispersion_) + 2.0 * observation + 2.0 * std::lgamma(observation + 1);
    if(observation == 0.0)
    {
        value += 2.0 * expectation / dispersion_;
    } else {
        value -= 2.0 * observation * std::log(observation);
        value += 2.0 * (observation * std::log(observation / expectation) - (observation - expectation)) / dispersion_;
    }
    return -0.5 * value;
}


/*
  Residuals for Quasi-Poisson family
*/


// `observation` is the response and `expectation` is its fitted mean.
const double QuasiPoisson::deviance_residual(const double &observation, const double &expectation, arma::uword) const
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
const double QuasiPoisson::pearson_residual(const double &observation, const double &expectation, arma::uword) const
{
    return std::pow(observation - expectation, 2) / expectation;
}



/*
  Additional methods for Quasi-Poisson family
*/

// Check that all candidate means in `x` are finite and strictly positive.
const bool QuasiPoisson::valid_expectation(const arma::mat &x) const 
{
  return x.is_finite() && arma::all(arma::vectorise(x) > 0.0);
}

// Evaluate the quasi-Poisson variance at means `expectations` and dispersions `dispersion_`.
const arma::mat QuasiPoisson::variance_fun(const arma::mat &expectations, const arma::mat &dispersion_) const
{
    return expectations % dispersion_;
}

/*
    Define various link functions for the Quasi-Poisson family
*/



/*
  Define linear model, i.e. the 'identity' link of the Poisson distribution.
  This results in the extended linear PSTARMA model
  Link function: g(mu) = mu
  Observation transformation: h(y) = y
  Link transformation: h(psi) = psi
*/
class LinearQuasiPoisson : public QuasiPoisson {
  protected:
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
  public:
    // Configure the quasi-Poisson family with an identity link.
    // Dispersion may be shared or vary by location or time.
    // `sampling_method` selects the random count generator.
    // `copula_obj` optionally supplies dependence across locations.
    LinearQuasiPoisson(const Rcpp::RObject &dispersion, const std::string& sampling_method, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : QuasiPoisson(sampling_method, dispersion, true, true, copula_obj, "identity"){};
    // Destroy the LinearQuasiPoisson object.
    ~LinearQuasiPoisson() = default;
};

// Map link value `x` to a mean with the identity inverse link.
const double LinearQuasiPoisson::inverse_link(const double x, arma::uword) const
{
  return x;
}

// Map mean `x` to the link scale with the identity link.
const double LinearQuasiPoisson::link(const double x, arma::uword) const
{
  return x;
}

// Evaluate the identity inverse-link slope at link value `x`.
const double LinearQuasiPoisson::derivative_inverse_link(const double x, arma::uword) const
{
  return 1.0;
}


// Use observed value `x` directly in autoregression.
const double LinearQuasiPoisson::observation_trafo(const double x, arma::uword) const
{
  return x;
}


/*
  Define log-linear model, i.e. the 'log' link of the Poisson distribution.
  This results in the log-linear PSTARMA model
  Link function: g(mu) = log(mu)
  Observation transformation: h(y) = log(y + constant)
  Link transformation: h(psi) = psi
*/

class LogQuasiPoisson : public QuasiPoisson {
  protected:
    const double added_constant;
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
  public:
    // Configure the quasi-Poisson family with a log link.
    // Dispersion may be shared or vary by location or time.
    // `constant` offsets observations before taking logs.
    // `sampling_method` selects the random count generator.
    // `copula_obj` optionally supplies dependence across locations.
    LogQuasiPoisson(const Rcpp::RObject &dispersion, const std::string& sampling_method, double constant, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : QuasiPoisson(sampling_method, dispersion, true, false, copula_obj, "log"), added_constant(constant){};
    // Destroy the LogQuasiPoisson object.
    ~LogQuasiPoisson() = default;
};

// Map link value `x` to a mean with the log inverse link.
const double LogQuasiPoisson::inverse_link(const double x, arma::uword) const
{
  return exp(x);
}

// Map mean `x` to the link scale with the log link.
const double LogQuasiPoisson::link(const double x, arma::uword) const
{
  return std::log(x);
}

// Evaluate the log inverse-link slope at link value `x`.
const double LogQuasiPoisson::derivative_inverse_link(const double x, arma::uword) const
{
  return exp(x);
}


// Take the log of observed value `x` plus the configured offset for autoregression.
const double LogQuasiPoisson::observation_trafo(const double x, arma::uword) const
{
  return log(x + added_constant);
}


/*
  Define square root model, i.e. the 'sqrt' link of the Poisson distribution.
  Link function: g(mu) = sqrt(mu)
  Observation transformation: h(y) = 2.0 * sqrt(y + 3/8) Anscombe transformation (of Poisson for approximation) (Outdated, because caused problems)
  Link transformation: h(psi) = psi
*/

class SqrtQuasiPoisson : public QuasiPoisson {
  protected:
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
  public:
    // Configure the quasi-Poisson family with a square-root link.
    // Dispersion may be shared or vary by location or time.
    // `sampling_method` selects the random count generator.
    // `copula_obj` optionally supplies dependence across locations.
    SqrtQuasiPoisson(const Rcpp::RObject &dispersion, const std::string& sampling_method, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : QuasiPoisson(sampling_method, dispersion, true, true, copula_obj, "sqrt"){};
    // Destroy the SqrtQuasiPoisson object.
    ~SqrtQuasiPoisson() = default;
};


// Map link value `x` to a mean with the square-root inverse link.
const double SqrtQuasiPoisson::inverse_link(const double x, arma::uword) const
{
  return pow(x, 2);
}

// Map mean `x` to the link scale with the square-root link.
const double SqrtQuasiPoisson::link(const double x, arma::uword) const
{
  return std::sqrt(x);
}

// Evaluate the square-root inverse-link slope at link value `x`.
const double SqrtQuasiPoisson::derivative_inverse_link(const double x, arma::uword) const
{
  return 2 * x;
}

// Use the square root of observed count `x` for autoregression.
const double SqrtQuasiPoisson::observation_trafo(const double x, arma::uword) const
{
  // return 2.0 * std::sqrt(x + 3.0/8.0);
  return std::sqrt(x);
}


/*
  Define approximately linear model, i.e. the 'softplus' link of the Poisson distribution from the work of Jahn et al. (2023)
  Link function: g(mu) = log(1 + exp(mu/constant)) * constant
  Observation transformation: h(y) = y
  Link transformation: h(psi) = log(1 + exp(psi/constant)) * constant = mu
*/

class SoftPlusQuasiPoisson : public QuasiPoisson {
  protected:
    const double tuning_param;
    virtual const double inverse_link(const double x, arma::uword) const;
    virtual const double link(const double x, arma::uword) const;
    virtual const double derivative_inverse_link(const double x, arma::uword) const;
    virtual const double observation_trafo(const double x, arma::uword) const;
    virtual const double link_trafo(const double x, arma::uword) const;
    virtual const double derivative_link_trafo(const double x, arma::uword) const;
  public:
    // Configure the quasi-Poisson family with a softplus link.
    // Dispersion may be shared or vary by location or time.
    // `constant` controls link smoothing.
    // `sampling_method` selects the random count generator.
    // `copula_obj` optionally supplies dependence across locations.
    SoftPlusQuasiPoisson(const Rcpp::RObject &dispersion, const std::string& sampling_method, double constant, const Rcpp::Nullable<Rcpp::S4> &copula_obj) : QuasiPoisson(sampling_method, dispersion, false, false, copula_obj, "softplus"), tuning_param(constant){};
    // Destroy the SoftPlusQuasiPoisson object.
    ~SoftPlusQuasiPoisson() = default;
};



// Map link value `x` to a mean with the softplus inverse link.
const double SoftPlusQuasiPoisson::inverse_link(const double x, arma::uword) const
{
  return soft_links::softplus_mean(x, tuning_param);
}

// Map mean `x` to the link scale with the softplus link.
const double SoftPlusQuasiPoisson::link(const double x, arma::uword) const
{
  return soft_links::softplus_link(x, tuning_param);
}

// Evaluate the softplus inverse-link slope at link value `x`.
const double SoftPlusQuasiPoisson::derivative_inverse_link(const double x, arma::uword) const
{
  return soft_links::logistic(x / tuning_param);
}


// Use observed value `x` directly in autoregression.
const double SoftPlusQuasiPoisson::observation_trafo(const double x, arma::uword) const
{
  return x;
}

// Apply softplus to past link value `x` for feedback.
const double SoftPlusQuasiPoisson::link_trafo(const double x, arma::uword) const
{
  return soft_links::softplus_mean(x, tuning_param);
}

// Evaluate the feedback transformation slope at link value `x`.
const double SoftPlusQuasiPoisson::derivative_link_trafo(const double x, arma::uword) const
{
  return soft_links::logistic(x / tuning_param);
}



/*
  Factory methods for Quasi-Poisson family
*/
// `family` supplies the R family settings, and `copula_obj` supplies spatial dependence.
QuasiPoisson* QuasiPoisson::create(const Rcpp::List &family, const Rcpp::Nullable<Rcpp::S4> &copula_obj)
{
    std::string link = Rcpp::as<std::string>(family["link"]);
    std::string sampling_method = Rcpp::as<std::string>(family["sampling_method"]);
    Rcpp::RObject dispersion = family["dispersion"];
    if(link == "log")
    {
      double constant = 1.0;
      if(family.containsElementNamed("const"))
      {
        Rcpp::NumericVector temp_const = family["const"];
        constant = temp_const[0];
      }
      return new LogQuasiPoisson(dispersion, sampling_method, constant, copula_obj);
    } 
    else if(link == "identity") 
    {
      return new LinearQuasiPoisson(dispersion, sampling_method, copula_obj);
    } 
    else if(link == "sqrt")
    {
      return new SqrtQuasiPoisson(dispersion, sampling_method, copula_obj);
    }
    else if(link == "softplus") 
    {
      double constant = 1.0;
      if(family.containsElementNamed("const"))
      {
        Rcpp::NumericVector temp_const = family["const"];
        constant = temp_const[0];
      }
      return new SoftPlusQuasiPoisson(dispersion, sampling_method, constant, copula_obj);
    } 
    else 
    {
      throw std::invalid_argument("The desired link is currently not yet implemented.");
    }
}
