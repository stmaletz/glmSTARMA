/*
-----------------------------------------------------------------------------
    File: family_distributions.h
    Purpose: Declare the concrete distributions used by the native Family factory
    Author: Steffen Maletz
    Last modified: 2026-12-17
-----------------------------------------------------------------------------
*/

#ifndef FAMILY_DISTRIBUTIONS_H
#define FAMILY_DISTRIBUTIONS_H

#include "family.h"

/*
    Poisson distribution family
    Additional attribute:
      * fast_sampling: Boolean indicating whether to use fast sampling method for random number generation
        If true, uses inversion method is used, otherwise the data is generated using the Poisson process
*/
class Poisson : public Family
{
  protected:
    const bool use_fast_sampling;
    virtual const arma::vec random_observation_independent(const arma::vec &expectation) const;
    virtual const arma::vec random_observation(const arma::vec &expectation) const;
    virtual const arma::vec random_observation_independent(const arma::vec &expectation, const arma::vec &dispersion_) const;
    virtual const arma::vec random_observation(const arma::vec &expectation, const arma::vec &dispersion_) const;
    virtual const arma::vec random_observation_fast(const arma::vec &expectation) const;
    virtual const arma::vec random_observation_slow(const arma::vec &expectation) const;
    virtual const double log_likelihood(const double &observation, const double &expectation, const double &dispersion_, arma::uword) const;
    virtual const double deviance_residual(const double &observation, const double &expectation, arma::uword) const;
    virtual const double pearson_residual(const double &observation, const double &expectation, arma::uword) const;
  public:
    // Configure the Poisson family.
    // `fast_sampling` selects quantile inversion for copula draws.
    // `identity_link_trafo` flags unchanged feedback links, and `only_positive` restricts
    // coefficients to nonnegative values.
    // `link_name_r` identifies the link in R.
    // `copula_obj` optionally supplies dependence across locations.
    Poisson(const bool &fast_sampling, const bool &identity_link_trafo, const bool &only_positive, const Rcpp::Nullable<Rcpp::S4> &copula_obj, const char* link_name_r) : Family(Rcpp::RObject(Rcpp::NumericVector::create(1.0)), identity_link_trafo, only_positive, copula_obj, "poisson", link_name_r), use_fast_sampling(fast_sampling) {};
    static Poisson* create(const Rcpp::List &family, const Rcpp::Nullable<Rcpp::S4> &copula_obj);
    // Destroy the Poisson object.
    virtual ~Poisson() = default;
    virtual const bool valid_expectation(const arma::mat &x) const;
    virtual const arma::mat variance_fun(const arma::mat &expectations, const arma::mat &dispersion_) const;
};

/*
 Parts of the following algorithm are translated and adapted from
 the R package 'RNGforGDP', licensed under the GNU General Public License.
 The translated code is used in the QuasiPoisson family for random number generation,
 See QuasiPoisson::rgpoisson_branching and the generalized Poisson samplers.
 Original source: Function GenUniGpois in RNGforGDP package
 Original authors: Hesen Li, Ruizhe Chen, Hai Nguyen, Yu-Che Chung, Ran Gao, Hakan Demirtas
*/

/*
    Family for Quasi-Poisson model (over- or underdispersed Poisson)
    Additional attribute:
      * sampling_method: Method used for random number generation ("branching", "negbin", "chop_down", "build_up")
        - "branching": Independent branching processes for dispersion of at least 1
        - "negbin": Use reparameterized Negative binomial distribution (only for overdispersion)
        - "chop_down": Generalized Poisson distribution using chop-down algorithm
        - "build_up": Generalized Poisson distribution using build-up algorithm
*/
class QuasiPoisson : public Family
{
  private:
    int (QuasiPoisson::*random_generator)(const double&, const double&, const double&) const;
    // Translated code from RNGforGDP package with suitable transformation of dispersion parameter
    // Draw a generalized Poisson count by branching with mean `mu` and dispersion `phi`.
    int rgpoisson_branching(const double &mu, const double &phi, const double &) const {
      if (!std::isfinite(phi) || phi < 1.0) {
        Rcpp::stop("The 'branching' sampling method requires finite dispersion of at least 1.");
      }
      const double root_dispersion = std::sqrt(phi);
      const double lambda = 1.0 - 1.0 / root_dispersion;
      const double max_count = std::numeric_limits<int>::max();
      double current = R::rpois(mu / root_dispersion);
      double total = current;
      while (current > 0 && total <= max_count) {
        current = R::rpois(lambda * current);
        total += current;
      }
      if (!std::isfinite(total) || total > max_count) {
        Rcpp::stop("The 'branching' sample is outside the supported integer range.");
      }
      return static_cast<int>(total);
    };
    int rgpoisson_chop_down(const double &mu, const double &phi, const double &u) const;
    int rgpoisson_build_up(const double &mu, const double &phi, const double &u) const;
    // Draw a count by negative binomial or Poisson inversion.
    // `mu` is the mean, `phi` is dispersion, and `u` is a uniform probability.
    int rquasi_negbin(const double &mu, const double &phi, const double &u) const {
      // Only for phi >= 1
      if (mu == 0.0) return 0;
      int sample;
      if(phi > 1.0)
      {
        double size = mu / (phi - 1.0);  // r
        double prob = size / (size + mu);
        sample = R::qnbinom(u, size, prob, true, false);
      } else {
        sample = R::qpois(u, mu, true, false);
      }
      return sample;
    };
  protected:
    const std::string sampling_method;
    virtual const arma::vec random_observation_independent(const arma::vec &expectation) const;
    virtual const arma::vec random_observation(const arma::vec &expectation) const;
    virtual const arma::vec random_observation_independent(const arma::vec &expectation, const arma::vec &dispersion_) const;
    virtual const arma::vec random_observation(const arma::vec &expectation, const arma::vec &dispersion_) const;
    virtual const double log_likelihood(const double &observation, const double &expectation, const double &dispersion_, arma::uword) const;
    virtual const double deviance_residual(const double &observation, const double &expectation, arma::uword) const;
    virtual const double pearson_residual(const double &observation, const double &expectation, arma::uword) const;
  public:
    // Configure the quasi-Poisson family.
    // Dispersion may be shared or vary by location or time.
    // `sampling_method` selects the random count generator.
    // `identity_link_trafo` flags unchanged feedback links, and `only_positive` restricts
    // coefficients to nonnegative values.
    // `link_name_r` identifies the link in R.
    // `copula_obj` optionally supplies dependence across locations.
    QuasiPoisson(const std::string& sampling_method, const Rcpp::RObject &dispersion, const bool &identity_link_trafo, const bool &only_positive, const Rcpp::Nullable<Rcpp::S4> &copula_obj, const char* link_name_r) : Family(dispersion, identity_link_trafo, only_positive, copula_obj, "quasipoisson", link_name_r), sampling_method(sampling_method){
      if (sampling_method == "branching") {
        if (use_dependence) {
          Rcpp::stop("The 'branching' sampling method cannot be combined with a copula.");
        }
        random_generator = &QuasiPoisson::rgpoisson_branching;
      } else if (sampling_method == "negbin") {
        random_generator = &QuasiPoisson::rquasi_negbin;
      } else if (sampling_method == "chop_down") {
        random_generator = &QuasiPoisson::rgpoisson_chop_down;
      } else if (sampling_method == "build_up") {
        random_generator = &QuasiPoisson::rgpoisson_build_up;
      }
    };
    static QuasiPoisson* create(const Rcpp::List &family, const Rcpp::Nullable<Rcpp::S4> &copula_obj);
    // Destroy the QuasiPoisson object.
    virtual ~QuasiPoisson() = default;
    virtual const bool valid_expectation(const arma::mat &x) const;
    virtual const arma::mat variance_fun(const arma::mat &expectations, const arma::mat &dispersion_) const;
};


/*
    Normal (Gaussian) distribution family
*/
class Normal : public Family
{
  protected:
    virtual const arma::vec random_observation_independent(const arma::vec &expectation) const;
    virtual const arma::vec random_observation(const arma::vec &expectation) const;
    virtual const arma::vec random_observation_independent(const arma::vec &expectation, const arma::vec &dispersion_) const;
    virtual const arma::vec random_observation(const arma::vec &expectation, const arma::vec &dispersion_) const;
    virtual const double log_likelihood(const double &observation, const double &expectation, const double &dispersion_, arma::uword) const;
    virtual const double deviance_residual(const double &observation, const double &expectation, arma::uword) const;
    virtual const double pearson_residual(const double &observation, const double &expectation, arma::uword) const;
  public:
    // Configure the Gaussian family.
    // Dispersion may be shared or vary by location or time.
    // `identity_link_trafo` flags unchanged feedback links, and `only_positive` restricts
    // coefficients to nonnegative values.
    // `link_name_r` identifies the link in R.
    // `copula_obj` optionally supplies dependence across locations.
    Normal(const Rcpp::RObject &dispersion, const bool &identity_link_trafo, const bool &only_positive, const Rcpp::Nullable<Rcpp::S4> &copula_obj, const char* link_name_r) : Family(dispersion, identity_link_trafo, only_positive, copula_obj, "gaussian", link_name_r) {};
    static Normal* create(const Rcpp::List &family, const Rcpp::Nullable<Rcpp::S4> &copula_obj);
    // Destroy the Normal object.
    virtual ~Normal() = default;
    virtual const bool valid_expectation(const arma::mat &x) const;
    virtual const arma::mat variance_fun(const arma::mat &expectations, const arma::mat &dispersion_) const;
};


// Negative Binomial
class NegativeBinomial : public Family
{
  protected:
    // const double dispersion;
    virtual const arma::vec random_observation_independent(const arma::vec &expectation) const;
    virtual const arma::vec random_observation(const arma::vec &expectation) const;
    virtual const arma::vec random_observation_independent(const arma::vec &expectation, const arma::vec &dispersion_) const;
    virtual const arma::vec random_observation(const arma::vec &expectation, const arma::vec &dispersion_) const;
    virtual const double log_likelihood(const double &observation, const double &expectation, const double &dispersion_, arma::uword) const;
    virtual const double deviance_residual(const double &observation, const double &expectation, arma::uword) const;
    virtual const double pearson_residual(const double &observation, const double &expectation, arma::uword) const;
  public:
    // Configure the negative binomial family.
    // Dispersion may be shared or vary by location or time.
    // `identity_link_trafo` flags unchanged feedback links, and `only_positive` restricts
    // coefficients to nonnegative values.
    // `link_name_r` identifies the link in R.
    // `copula_obj` optionally supplies dependence across locations.
    NegativeBinomial(const Rcpp::RObject &dispersion, const bool &identity_link_trafo, const bool &only_positive, const Rcpp::Nullable<Rcpp::S4> &copula_obj, const char* link_name_r) : Family(dispersion, identity_link_trafo, only_positive, copula_obj, "negative_binomial", link_name_r) {};
    static NegativeBinomial* create(const Rcpp::List &family, const Rcpp::Nullable<Rcpp::S4> &copula_obj);
    // Destroy the NegativeBinomial object.
    virtual ~NegativeBinomial() = default;
    virtual const bool valid_expectation(const arma::mat &x) const;
    virtual const arma::mat variance_fun(const arma::mat &expectations, const arma::mat &dispersion_) const;
};


/*
    Inverse Gaussian distribution family
*/
class InverseGauss : public Family
{
  protected:
    // const double dispersion;
    virtual const arma::vec random_observation_independent(const arma::vec &expectation) const;
    virtual const arma::vec random_observation(const arma::vec &expectation) const;
    virtual const arma::vec random_observation_independent(const arma::vec &expectation, const arma::vec &dispersion_) const;
    virtual const arma::vec random_observation(const arma::vec &expectation, const arma::vec &dispersion_) const;
    virtual const double log_likelihood(const double &observation, const double &expectation, const double &dispersion_, arma::uword) const;
    virtual const double deviance_residual(const double &observation, const double &expectation, arma::uword) const;
    virtual const double pearson_residual(const double &observation, const double &expectation, arma::uword) const;
  public:
    // Configure the inverse Gaussian family.
    // Dispersion may be shared or vary by location or time.
    // `identity_link_trafo` flags unchanged feedback links, and `only_positive` restricts
    // coefficients to nonnegative values.
    // `link_name_r` identifies the link in R.
    // `copula_obj` optionally supplies dependence across locations.
    InverseGauss(const Rcpp::RObject &dispersion, const bool &identity_link_trafo, const bool &only_positive, const Rcpp::Nullable<Rcpp::S4> &copula_obj, const char* link_name_r) : Family(dispersion, identity_link_trafo, only_positive, copula_obj, "inverse_gaussian", link_name_r) {};
    static InverseGauss* create(const Rcpp::List &family, const Rcpp::Nullable<Rcpp::S4> &copula_obj);
    // Destroy the InverseGauss object.
    virtual ~InverseGauss() = default;
    virtual const bool valid_expectation(const arma::mat &x) const;
    virtual const arma::mat variance_fun(const arma::mat &expectations, const arma::mat &dispersion_) const;
};


/*
    Gamma distribution family
*/
class Gamma : public Family
{
  protected:
    double shape;
    arma::mat shape_matrix;
    virtual const arma::vec random_observation_independent(const arma::vec &expectation) const;
    virtual const arma::vec random_observation(const arma::vec &expectation) const;
    virtual const arma::vec random_observation_independent(const arma::vec &expectation, const arma::vec &dispersion_) const;
    virtual const arma::vec random_observation(const arma::vec &expectation, const arma::vec &dispersion_) const;
    virtual const double log_likelihood(const double &observation, const double &expectation, const double &dispersion_, arma::uword) const;
    virtual const double deviance_residual(const double &observation, const double &expectation, arma::uword) const;
    virtual const double pearson_residual(const double &observation, const double &expectation, arma::uword) const;
  public:
    // Configure the gamma family.
    // Dispersion may be shared or vary by location or time.
    // `identity_link_trafo` flags unchanged feedback links, and `only_positive` restricts
    // coefficients to nonnegative values.
    // `link_name_r` identifies the link in R.
    // `copula_obj` optionally supplies dependence across locations.
    Gamma(const Rcpp::RObject &dispersion, const bool &identity_link_trafo, const bool &only_positive, const Rcpp::Nullable<Rcpp::S4> &copula_obj, const char* link_name_r) : Family(dispersion, identity_link_trafo, only_positive, copula_obj, "gamma", link_name_r){
      if(this->const_dispersion)
      {
        shape = 1.0 / this->dispersion;
      } else {
        shape_matrix = 1.0 / this->dispersion_matrix;
      }
    };
    static Gamma* create(const Rcpp::List &family, const Rcpp::Nullable<Rcpp::S4> &copula_obj);
    // Destroy the Gamma object.
    virtual ~Gamma() = default;
    virtual const bool valid_expectation(const arma::mat &x) const;
    virtual const arma::mat variance_fun(const arma::mat &expectations, const arma::mat &dispersion_) const;
};

namespace binomial {
    // Return the shared trial count or look up the count for `row` in `sizes`.
    inline arma::uword trial_count(const arma::uvec &sizes, arma::uword row)
    {
        return sizes(sizes.n_elem > 1 ? row % sizes.n_elem : 0);
    }

    bool valid_expectation(const arma::mat &means, const arma::uvec &sizes, bool include_boundaries = true);
    arma::mat variance(arma::mat means, const arma::uvec &sizes);
}

/*
    Binomial distribution family
    Additional attribute:
      * n_upper: Number of trials (can be vector for varying number of trials)
*/
class Binomial : public Family
{
  protected:
    const arma::uvec n_upper;
    const arma::vec random_observation_independent(const arma::vec &expectation) const override;
    const arma::vec random_observation(const arma::vec &expectation) const override;
    const arma::vec random_observation_independent(const arma::vec &expectation, const arma::vec &dispersion_) const override;
    const arma::vec random_observation(const arma::vec &expectation, const arma::vec &dispersion_) const override;
    const double log_likelihood(const double &observation, const double &expectation, const double &dispersion_, arma::uword) const override;
    const double deviance_residual(const double &observation, const double &expectation, arma::uword) const override;
    const double pearson_residual(const double &observation, const double &expectation, arma::uword) const override;
  public:
    // Configure the binomial family.
    // `n` supplies the shared or location-specific trial counts.
    // `identity_link_trafo` flags unchanged feedback links, and `only_positive` restricts
    // coefficients to nonnegative values.
    // `link_name_r` identifies the link in R.
    // `copula_obj` optionally supplies dependence across locations.
    Binomial(const arma::uvec &n, const bool &identity_link_trafo, const bool &only_positive, const Rcpp::Nullable<Rcpp::S4> &copula_obj, const char* link_name_r) : Family(Rcpp::NumericVector::create(1.0), identity_link_trafo, only_positive, copula_obj, "binomial", link_name_r), n_upper(n) {};
    static Binomial* create(const Rcpp::List &family, const Rcpp::Nullable<Rcpp::S4> &copula_obj);
    // Destroy the Binomial object.
    virtual ~Binomial() = default;
    const bool valid_expectation(const arma::mat &x) const override;
    bool valid_fit_expectation(const arma::mat &x) const override;
    const arma::mat variance_fun(const arma::mat &expectations, const arma::mat &dispersion_) const override;
};


/*
    Family for Quasi-Binomial model (over- or underdispersed Binomial)
    Additional attribute:
      * n_upper: Number of trials (can be vector for varying number of trials)
    Additional method:
      * rquasi: Random number generator for Quasi-Binomial distribution (contemporaneous independence)
      * rquasi_dependent: Random number generator for Quasi-Binomial distribution based on uniforms (generated with contemporaneous dependence by copula)
        - For underdispersion a normal approximation is used
        - For overdispersion a correlated Bernoulli sequence is generated based and the number of successes is counted.
          The correlation is calculated based on the dispersion parameter.
    Sampling requires dispersion in (0, n] for multiple trials, and dispersion 1 for a single trial.
*/

class QuasiBinomial : public Family
{
  private:
    arma::vec constant_sampling_dispersion(arma::uword locations) const;
    // Draw one quasi-binomial count for `n` trials with success probability `p` and the given
    // `dispersion`.
    const int rquasi(const unsigned int &n, const double &p, const double &dispersion) const {
      if (n == 1) {
        return R::runif(0.0, 1.0) < p;
      }
      int number;
      if(dispersion >= 1.0){
      double rho = std::sqrt((dispersion - 1.0) / (n - 1));
      const auto buffer_size = checked_dimension_sum(n, 1, "Quasi-binomial trial buffer");
      checked_matrix_elements(buffer_size, 1, "Quasi-binomial trial buffer");
      arma::uvec bernoulli_sequence = (arma::randu<arma::vec>(buffer_size) < p);
      arma::uvec mixing = (arma::randu<arma::vec>(n) < rho);
      arma::uvec result = mixing * bernoulli_sequence(0) + (1 - mixing) % bernoulli_sequence.subvec(1, n);
      number = static_cast<int>(arma::accu(result));
    } else {
      double mu = n * p;
      double sd = std::sqrt(n * p * (1.0 - p) * dispersion);
      arma::vec value(1, arma::fill::randn);
      value *= sd;
      value += mu;
      value.clamp(0.0, n);
      value = arma::round(value);
      number = static_cast<int>(value(0));
    }
    return number;
  };
  // Draw one quasi-binomial count for `n` trials with probability `p` and the given `dispersion`.
  // `uniforms1` supplies the Bernoulli or normal inputs, and `uniforms2` supplies the mixing draws.
  const int rquasi_dependent(const unsigned int &n, const double &p, const double &dispersion, const arma::vec &uniforms1, const arma::vec &uniforms2) const {
      if (n == 1) {
        return uniforms1(0) < p;
      }
      int number;
      if(dispersion >= 1.0){
      double rho = std::sqrt((dispersion - 1.0) / (n - 1));
      arma::uvec bernoulli_sequence = (uniforms1 < p);
      arma::uvec mixing = (uniforms2 < rho);
      arma::uvec result = mixing * bernoulli_sequence(0) + (1 - mixing) % bernoulli_sequence.subvec(1, n);
      number = static_cast<int>(arma::accu(result));
    } else {
      double mu = n * p;
      double sd = std::sqrt(n * p * (1.0 - p) * dispersion);
      arma::vec value(1);
      value(0) = R::qnorm(uniforms1(0), mu, sd, true, false);
      value.clamp(0.0, n);
      value = arma::round(value);
      number = static_cast<int>(value(0));
    }
    return number;
  };


  protected:
    const arma::uvec n_upper;
    const arma::vec random_observation_independent(const arma::vec &expectation) const override;
    const arma::vec random_observation(const arma::vec &expectation) const override;
    const arma::vec random_observation_independent(const arma::vec &expectation, const arma::vec &dispersion_) const override;
    const arma::vec random_observation(const arma::vec &expectation, const arma::vec &dispersion_) const override;
    const double log_likelihood(const double &observation, const double &expectation, const double &dispersion_, arma::uword) const override;
    const double deviance_residual(const double &observation, const double &expectation, arma::uword) const override;
    const double pearson_residual(const double &observation, const double &expectation, arma::uword) const override;
  public:
    // Configure the quasi-binomial family.
    // Dispersion may be shared or vary by location or time.
    // `n` supplies the shared or location-specific trial counts.
    // `identity_link_trafo` flags unchanged feedback links, and `only_positive` restricts
    // coefficients to nonnegative values.
    // `link_name_r` identifies the link in R.
    // `copula_obj` optionally supplies dependence across locations.
    QuasiBinomial(const arma::uvec &n, const Rcpp::RObject &dispersion, const bool &identity_link_trafo, const bool &only_positive, const Rcpp::Nullable<Rcpp::S4> &copula_obj, const char* link_name_r) : Family(dispersion, identity_link_trafo, only_positive, copula_obj, "binomial", link_name_r), n_upper(n) {};
    static QuasiBinomial* create(const Rcpp::List &family, const Rcpp::Nullable<Rcpp::S4> &copula_obj);
    // Destroy the QuasiBinomial object.
    virtual ~QuasiBinomial() = default;
    const bool valid_expectation(const arma::mat &x) const override;
    bool valid_fit_expectation(const arma::mat &x) const override;
    const arma::mat variance_fun(const arma::mat &expectations, const arma::mat &dispersion_) const override;
};

#endif
