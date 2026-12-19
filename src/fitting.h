/*
-----------------------------------------------------------------------------
    File: fitting.h
    Purpose: Declare the shared optimizer interface and fit statistics
    Author: Steffen Maletz
    Last modified: 2026-12-17
-----------------------------------------------------------------------------
*/

#ifndef FITTING_H
#define FITTING_H


/*
    Abstract base class for different optimization methods used for fitting the model
    Defines the interface for fitting functions and contains common attributes
    Attributes:
      * method: Character vector indicating the optimization method used
      * algorithm: Character vector indicating the specific algorithm used within the optimization method
      * fcounter: Counter for number of function evaluations during fitting
      * grcounter: Counter for number of gradient evaluations during fitting
      * info_counter: Additional backend counter reported in the hecount field
      * fitting_time: Time taken for the fitting process
      * start_vector: Starting values used for optimization
      * converged: Boolean indicating whether optimization converged
      * convergence_code: Integer code indicating convergence status
      * message: Character vector with message from optimization routine
    Methods:
      * fit: Pure virtual method to perform the fitting given starting values
      * get_algorithm_info: Returns a list with method and algorithm information
      * get_fitting_info: Returns a list with fitting statistics
      * create: Static factory method to create FittingObject instances based on control settings
*/

class FittingObject{
    protected:
    const Rcpp::CharacterVector method; // Set in Constructor
    const Rcpp::CharacterVector algorithm; // Set in Konstruktor
    unsigned int fcounter; // set in fit
    unsigned int grcounter; // set in fit
    unsigned int info_counter; // set in fit
    long long int fitting_time; // set in fit
    arma::vec start_vector; // set in fit
    bool converged; // set in fit
    int convergence_code;
    Rcpp::CharacterVector message; // set in fit
    public:
    // Initialize shared fit statistics for the selected optimizer.
    FittingObject(const char* methode, const char* alg) : method(methode), algorithm(alg)
    {
        fcounter = 0;
        grcounter = 0;
        info_counter = 0;
    };
    // Destroy the FittingObject object.
    virtual ~FittingObject() = default;
    // Fit on the last n_obs effective time points for DGLM refits and dispersion fits.
    virtual arma::vec fit(arma::vec start_value, const unsigned int &n_obs) = 0;
    // Fit the full effective window for a GLM or the initial DGLM mean fit.
    virtual arma::vec fit(arma::vec start_value) = 0;
    Rcpp::List get_algorithm_info() const 
    {
        return Rcpp::List::create(Rcpp::Named("method") = method, Rcpp::Named("algorithm") = algorithm);
    };
    Rcpp::List get_fitting_info() const
    {
        return Rcpp::List::create(Rcpp::Named("start") = start_vector, Rcpp::Named("fncount") = fcounter, Rcpp::Named("grcount") = grcounter,
        Rcpp::Named("hecount") = info_counter, Rcpp::Named("fitting_time") = fitting_time,
        Rcpp::Named("convergence") = Rcpp::LogicalVector(converged), Rcpp::Named("message") = message);
    };
    // Return the starting coefficients used for optimization.
    const arma::vec get_start() const 
    {
        return start_vector;
    }
    // Return the elapsed fitting time in milliseconds.
    const long long int get_fitting_time() const 
    {
        return fitting_time;
    }
    // Return the optimizer's convergence code.
    const int get_convergence_code() const 
    {
        return convergence_code;
    }
    // Report whether the optimizer converged.
    const bool is_converged() const 
    {
        return converged;
    }
    // Return the number of objective evaluations.
    const unsigned int get_fncount() const 
    {
        return fcounter;
    }
    // Return the number of gradient evaluations.
    const unsigned int get_grcount() const 
    {
        return grcounter;
    }
    // Called by dglmstarma_cpp() when recording the additional optimizer count.
    // NLopt stores the constraint evaluations here. The optim backend records zero.
    const unsigned int get_hecount() const 
    {
        return info_counter;
    }
    static FittingObject * create(const arma::mat &ts, Design * model_design, Orders * orders, CovariateList * covariates, Neighborhood * W_ma, Family * fam, const Rcpp::List &control);
};


#endif
