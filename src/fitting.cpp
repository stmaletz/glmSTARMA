/*
-----------------------------------------------------------------------------
    File: fitting.cpp
    Purpose: Implement the native optim and NLopt optimizer backends
    Author: Steffen Maletz
    Last modified: 2026-12-19
-----------------------------------------------------------------------------
*/

// [[Rcpp::depends(roptim)]]
// [[Rcpp::depends(nloptr)]]
#include "glmstarma.h"
#include <nloptrAPI.h>
#include <roptim.h>
#include <chrono>
#include <exception>
using namespace roptim;

// Purpose
//   Share the fitted objective, its derivatives and start validation between optim and NLopt.
//
// Called by
//   - The optim and nloptr fitting objects in this file.
//
// Inputs and requirements
//   - The observations are stored by time and location. The design, orders, family and weights are
//     borrowed from the fit.
//   - n_obs selects the last effective time points used in the active optimizer call.
//
// Result and effects
//   - Exposes likelihood and derivative callbacks and stores exceptions until control returns from
//     the optimizer.
class optim_model : public Functor
{
    public:
    arma::vec ts_vec;
    const Orders * orders;
    Design * design;
    Family * family;
    Neighborhood * W_ma;

    arma::vec score;
    arma::mat information;
    unsigned int n_obs;
    const bool automatic_start;
    double infeasible_value = 0.0;
    std::exception_ptr callback_error;

    arma::mat fisher_transform;
    arma::vec fisher_origin;
    arma::vec parameter_buffer;

    // Bind the optimization callbacks to the model data and working design.
    // `ts` supplies observations, `model_orders` selects terms, and `fam` and `W_ma` define the
    // feedback recursion.
    // `automatic_start` allows adjustment of an infeasible starting vector.
    optim_model(const arma::mat &ts, const Orders *model_orders, Design *design, Family *fam,
                Neighborhood *W_ma, bool automatic_start)
        : ts_vec(arma::vectorise(ts.tail_cols(model_orders->n_obs_effective))),
          orders(model_orders), design(design), family(fam), W_ma(W_ma),
          score(model_orders->n_param), information(model_orders->n_param, model_orders->n_param),
          n_obs(model_orders->n_obs_effective), automatic_start(automatic_start) {}
    // Clear the borrowed pointers to model state.
    ~optim_model()
    {
        orders = nullptr;
        design = nullptr;
        family = nullptr;
        W_ma = nullptr;
    }

    // Purpose
    //   Test whether coefficients give admissible conditional means.
    //
    // Called by
    //   - prepare_start() and check_result() before and after the optimizer.
    //
    // Inputs and requirements
    //   - x follows the fitted model's coefficient order.
    //
    // Result and effects
    //   - Refreshes the design via Model::update_fit_links() and reports whether the resulting
    //     means are feasible.
    bool valid_means(const arma::vec &x) const
    {
        const arma::vec links = Model::update_fit_links(x, design, orders, W_ma, family);
        return family->valid_fit_expectation(family->inverse_link(links));
    }

    // Purpose
    //   Find a feasible start before the optimizer evaluates its objective.
    //
    // Called by
    //   - optim::fit() and nloptr::fit() before passing coefficients to their backend.
    //
    // Inputs and requirements
    //   - An automatic start can be replaced by an interior constant-mean model.
    //   - A user-supplied start must itself give valid fitted means.
    //
    // Result and effects
    //   - The starting vector may be updated in place. Infeasible starts raise an error.
    void prepare_start(arma::vec &start) const
    {
        if (valid_means(start)) return;
        if (automatic_start) {
            // A constant interior mean gives a feasible start for the link and family.
            double intercept;
            if (family->family_in_R == "binomial") {
                intercept = family->link_name == "identity" ? 0.5 : 0.0;
            } else {
                const arma::mat unit_mean(1, 1, arma::fill::ones);
                intercept = arma::as_scalar(family->link(unit_mean));
            }
            start.zeros();
            start.subvec(orders->n_param_ma, orders->n_param_ma + orders->n_param_intercept - 1)
                .fill(intercept);
            if (valid_means(start)) return;
        }
        Rcpp::stop("Starting parameters give an invalid conditional mean for fitting the '%s' family.",
                   family->family_in_R.c_str());
    }

    // Purpose
    //   Validate the model at the coefficients returned by an optimizer.
    //
    // Called by
    //   - optim::fit() and nloptr::fit() before returning the estimate to the model fit.
    //
    // Inputs and requirements
    //   - estimate contains the coefficients accepted by the optimizer.
    //
    // Result and effects
    //   - Refreshes the fitted links and raises an error for invalid conditional means.
    void check_result(const arma::vec &estimate) const
    {
        if (!valid_means(estimate)) {
            Rcpp::stop("The fitted parameters give an invalid conditional mean for the '%s' family.",
                       family->family_in_R.c_str());
        }
    }

    // Purpose
    //   Set a finite objective penalty for infeasible optimizer trials.
    //
    // Called by
    //   - optim::fit() and nloptr::fit() after prepare_start().
    //
    // Inputs and requirements
    //   - start must be feasible and have a finite log-likelihood.
    //
    // Result and effects
    //   - Stores a penalty on the scale of the starting objective.
    //   - Also stores expected Fisher information when requested by optim::fit().
    void set_infeasible_value(const arma::vec &start, bool compute_information = false)
    {
        const double initial_value = -Model::log_likelihood(start, score, information, ts_vec, design,
                                                           orders, W_ma, family, false, compute_information, n_obs);
        if (!std::isfinite(initial_value)) {
            Rcpp::stop("Starting parameters give a non-finite log-likelihood for the '%s' family.",
                       family->family_in_R.c_str());
        }
        // L-BFGS-B needs a finite value for its line search. Use a value worse
        // than the initial objective and on the same numerical scale.
        infeasible_value = initial_value + std::max(1.0, std::abs(initial_value));
        if (!std::isfinite(infeasible_value)) {
            infeasible_value = std::numeric_limits<double>::max();
        }
    }

    // Purpose
    //   Convert an optimizer coordinate vector to model coefficients.
    //
    // Called by
    //   - The objective and gradient callbacks, and optim::fit() for the final estimate.
    //
    // Result and effects
    //   - Returns x directly when the dense transform is disabled. Otherwise, returns
    //     the transformed coefficients in a buffer reused across callback evaluations.
    const arma::vec &model_parameters(const arma::vec &x)
    {
        if (fisher_transform.is_empty()) {
            return x;
        }
        parameter_buffer = fisher_origin + fisher_transform * x;
        return parameter_buffer;
    }

    // Purpose
    //   Convert a log-likelihood to the minimization objective used by optim.
    //
    // Called by
    //   - optim_model::operator() when the optimizer requests an objective value.
    //
    // Inputs and requirements
    //   - The current fit has established its finite infeasible-value penalty.
    //
    // Result and effects
    //   - The negated log-likelihood or the penalty for a non-finite value.
    double minimization_value(double likelihood) const
    {
        return std::isfinite(likelihood) ? -likelihood : infeasible_value;
    }

    // Purpose
    //   Provide the objective for a call to R's optim implementation.
    //
    // Called by
    //   - roptim during an optim::fit() call.
    //
    // Inputs and requirements
    //   - x holds the current trial in optimizer coordinates.
    //
    // Result and effects
    //   - Returns a minimization value and records any C++ exception for the fit to rethrow.
    double operator()(const arma::vec &x) override {
        if (!callback_error) {
            try {
                const arma::vec &parameters = model_parameters(x);
                return minimization_value(Model::log_likelihood(parameters, score, information, ts_vec, design,
                                                                orders, W_ma, family, false, false, n_obs));
            } catch (...) {
                callback_error = std::current_exception();
            }
        }
        // Return a finite objective and zero gradient so R's optimizer can exit.
        return 0.0;
    }

    // Purpose
    //   Provide the derivative of the minimization objective.
    //
    // Called by
    //   - roptim while evaluating an optim trial.
    //
    // Inputs and requirements
    //   - x holds the current trial in optimizer coordinates. gr is the output buffer.
    //
    // Result and effects
    //   - Stores the derivative with respect to x in gr, or zeros when the trial cannot be evaluated.
    void Gradient(const arma::vec &x, arma::vec &gr) override {
        if (!callback_error) {
            try {
                const arma::vec &parameters = model_parameters(x);
                const double likelihood = Model::log_likelihood(parameters, gr, information, ts_vec, design,
                                                                orders, W_ma, family, true, false, n_obs);
                if (std::isfinite(likelihood)) {
                    gr = -gr;
                    // The chain rule maps the negative score to the scaled coordinates.
                    if (!fisher_transform.is_empty()) {
                        gr = fisher_transform.t() * gr;
                    }
                    return;
                }
            } catch (...) {
                callback_error = std::current_exception();
            }
        }
        gr.zeros();
    }
};

// Purpose
//   Run NLopt SLSQP with the structural coefficient constraints for a model fit.
//
// Called by
//   - FittingObject::create() when the control method is nloptr.
//
// Inputs and requirements
//   - The control list supplies the stopping tolerances and constraint mode.
//   - Constraint masks follow the native coefficient order.
//
// Result and effects
//   - Returns the fitted coefficients and stores evaluation counts, status and elapsed time.
class nloptr : public FittingObject {
    optim_model to_optimize;
    arma::uvec constrain_param;
    arma::uvec constrain_param2;
    std::unique_ptr<nlopt_opt_s, decltype(&nlopt_destroy)> opt{nullptr, nlopt_destroy};
    public:
    inline static int fcount = 0;
    inline static int gcount = 0;
    inline static int ccount = 0;
    // Configure the NLopt optimizer for observations `ts` and the supplied model state.
    // `model_orders`, `design`, `fam`, and `W_ma` define the objective. `control` sets the
    // algorithm and constraints.
    nloptr(const arma::mat &ts, const Orders * model_orders, Design * design, Family * fam, Neighborhood * W_ma, const Rcpp::List control) : FittingObject("nloptr", "SLSQP"), to_optimize(ts, model_orders, design, fam, W_ma, Rf_isString(control["parameter_init"])), constrain_param(model_orders->n_param, arma::fill::zeros), constrain_param2(model_orders->n_param, arma::fill::zeros)
    {
        Rcpp::LogicalVector constrained = control["constrained"]; // Default TRUE
        Rcpp::NumericVector constraint_tol = control["constraint_tol"]; // Default 1e-8
        Rcpp::CharacterVector constrain_method = control["constrain_method"];
        Rcpp::NumericVector xtol = control["reltol"]; // Default sqrt(.Machine$double.eps)
        Rcpp::IntegerVector maxit = control["maxit"];

        opt.reset(nlopt_create(NLOPT_LD_SLSQP, model_orders->n_param));
        if (!opt) {
            Rcpp::stop("Could not allocate the NLopt optimizer.");
        }
        nlopt_set_min_objective(opt.get(), neg_log_likelihood, this);

        if(fam->only_positive_parameters){
            std::vector<double> lb(model_orders->n_param, 0.0);
            nlopt_set_lower_bounds(opt.get(), lb.data());
        }
        
        if(model_orders->n_param_ma > 0){
            // Check if n_param_ma or n_param_intercept
            constrain_param.subvec(0, model_orders->n_param_ma - 1).fill(1);
            constrain_param2.subvec(0, model_orders->n_param_ma - 1).fill(1);
        }
        if(model_orders->n_param_ar > 0)
        {
            constrain_param.subvec(model_orders->n_param_ma + model_orders->n_param_intercept, model_orders->n_param_ma + model_orders->n_param_intercept + model_orders->n_param_ar - 1).fill(1);
        }

        if(constrained[0] & (fam->only_positive_parameters || (constrain_method[0] == "sum_of_absolutes"))){
            nlopt_add_inequality_constraint(opt.get(), constraint_sum_of_absolutes, &constrain_param, constraint_tol[0]);
        } else if(constrained[0] & (constrain_method[0] == "absolute_sum")){
            if(!fam->only_positive_parameters){
                std::vector<double> lb(model_orders->n_param);
                std::vector<double> ub(model_orders->n_param);

                for(unsigned int i = 0; i < model_orders->n_param; i++){
                    lb[i] = constrain_param[i] > 0 ? -1.0 : -HUGE_VAL;
                    ub[i] = constrain_param[i] > 0 ?  1.0 :  HUGE_VAL;
                }

                nlopt_set_lower_bounds(opt.get(), lb.data());
                nlopt_set_upper_bounds(opt.get(), ub.data());
            }
            nlopt_add_inequality_constraint(opt.get(), constraint_absolute_sum_lower, &constrain_param, constraint_tol[0]);
            nlopt_add_inequality_constraint(opt.get(), constraint_absolute_sum_upper, &constrain_param, constraint_tol[0]);
        } else if(constrained[0] & (constrain_method[0] == "soft") & (fam->link_name == "softplus" || fam->link_name == "softclipping")){
            // Only available for softplus and softclipping link functions
            nlopt_add_inequality_constraint(opt.get(), constraint_soft, &constrain_param, constraint_tol[0]);
            nlopt_add_inequality_constraint(opt.get(), constraint_sum_of_absolutes, &constrain_param2, constraint_tol[0]);
        }

        // Set stopping criteria
        nlopt_set_xtol_rel(opt.get(), xtol[0]);
        nlopt_set_maxeval(opt.get(), maxit[0]);
    }
    // Fit with NLopt from `start_value` using all effective time points.
    arma::vec fit(arma::vec start_value) override
    {
        return fit(start_value, to_optimize.orders->n_obs_effective);
    }


    // Fit with NLopt from `start_value` using the last `n_obs` effective time points.
    arma::vec fit(arma::vec start_value, const unsigned int &n_obs) override 
    {
        fcount = 0;
        gcount = 0;
        ccount = 0;
        to_optimize.n_obs = n_obs;
        to_optimize.prepare_start(start_value);
        to_optimize.set_infeasible_value(start_value);
        std::vector<double> start(start_value.begin(), start_value.end());

        double min_f = 0.0;
        start_vector = arma::vec(start_value);

        
        auto start_time = std::chrono::high_resolution_clock::now();
        to_optimize.callback_error = nullptr;
        nlopt_result res = nlopt_optimize(opt.get(), start.data(), &min_f);
        if (to_optimize.callback_error) {
            std::rethrow_exception(to_optimize.callback_error);
        }
        auto stop_time = std::chrono::high_resolution_clock::now();

        auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(stop_time - start_time);
        fitting_time = duration.count();

        fcounter = fcount;
        grcounter = gcount; 
        info_counter = ccount;
        convergence_code = res;
        converged = (res > 0 && res <= 4);
        message = Rcpp::CharacterVector("No message available");

        arma::vec res_vec(start.data(), start.size());
        to_optimize.check_result(res_vec);
        return res_vec;
    }

    // Purpose
    //   Adapt the C callback interface of NLopt to the native objective evaluator.
    //
    // Called by
    //   - NLopt from the optimizer created in the nloptr constructor.
    //
    // Inputs and requirements
    //   - func_data is the nloptr instance. x has n coefficients. grad is optional.
    //
    // Result and effects
    //   - Delegates to evaluate_objective(). An exception requests a forced stop and is rethrown in
    //     fit().
    static double neg_log_likelihood(unsigned int n, const double *x, double *grad, void *func_data)
    {
        auto &fit = *static_cast<nloptr *>(func_data);
        try {
            return fit.evaluate_objective(n, x, grad);
        } catch (...) {
            fit.to_optimize.callback_error = std::current_exception();
            nlopt_force_stop(fit.opt.get());
            if (grad) {
                std::fill_n(grad, n, 0.0);
            }
            return 0.0;
        }
    }

    // Purpose
    //   Evaluate an NLopt trial and fill its optional gradient.
    //
    // Called by
    //   - nloptr::neg_log_likelihood() inside the C callback boundary.
    //
    // Inputs and requirements
    //   - The trial vector follows the coefficient order for the current fit window.
    //
    // Result and effects
    //   - Returns the objective for minimization or a finite rejection value.
    //   - Updates the objective and gradient counts for the fit history.
    double evaluate_objective(unsigned int n, const double *x, double *grad) {
        fcount++;
        auto &model = to_optimize;
        arma::vec param(x, n);
        const double likelihood = Model::log_likelihood(param, model.score, model.information,
                                                        model.ts_vec, model.design, model.orders,
                                                        model.W_ma, model.family, grad != nullptr,
                                                        false, model.n_obs);
        if(grad)
        {
            gcount++;
            const bool finite = std::isfinite(likelihood);
            for(unsigned int i = 0; i < n; i++){
                grad[i] = finite ? -model.score(i) : 0.0;
            }
        }
        // SLSQP's line search uses a large rejection value for infeasible steps.
        return std::isfinite(likelihood) ? -likelihood : std::max(1e100, model.infeasible_value);
    }

    // Purpose
    //   Limit a smooth sum of absolute values over the selected lag coefficients.
    //
    // Called by
    //   - NLopt as a constraint for sum_of_absolutes and for feedback in the soft mode.
    //
    // Inputs and requirements
    //   - func_data points to the coefficient mask. grad is optional.
    //
    // Result and effects
    //   - The constraint is satisfied at values at or below zero. Writes derivatives when
    //     requested.
    static double constraint_sum_of_absolutes(unsigned int n, const double *x, double *grad, void *func_data){
        // sum_i |x_i| <= 1 (smooth approximation)
        ccount++;
        /*
        arma::uvec* y = static_cast<arma::uvec*>(func_data);
        arma::uvec temp;
        if(y)
        {
            temp = *y;
        }
        */
        const arma::uvec& temp = *static_cast<const arma::uvec*>(func_data);
        if(grad){
            for(unsigned int i = 0; i < n; i++)
            {
                grad[i] = temp(i) > 0 ? x[i] / std::sqrt( x[i] * x[i] + 1e-5) : 0.0;
            }
        }
        double value = 0.0;
        for(unsigned int i = 0; i < n; i++)
        {
            value += temp(i) * std::sqrt( x[i] * x[i] + 1e-5);
        }
        return (value - 1.0);
    }

    // Purpose
    //   Enforce the lower limit on the sum of selected lag coefficients.
    //
    // Called by
    //   - NLopt as the lower inequality in absolute_sum mode.
    //
    // Inputs and requirements
    //   - func_data points to the coefficient mask. grad is optional.
    //
    // Result and effects
    //   - The selected sum enters with a negative sign. Feasible points have values at or below
    //     zero.
    static double constraint_absolute_sum_lower(unsigned int n, const double *x, double *grad, void *func_data){
        // sum_i x_i >= -1
        ccount++;
        /*
        arma::uvec* y = static_cast<arma::uvec*>(func_data);
        arma::uvec temp;
        if(y)
        {
            temp = *y;
        }
        */
        const arma::uvec& temp = *static_cast<const arma::uvec*>(func_data);
        double value = 0.0;
        for(unsigned int i = 0; i < n; i++)
        {
            value += temp(i) * x[i];
        }
        if(grad){
            for(unsigned int i = 0; i < n; i++)
            {
                grad[i] = temp(i) > 0 ? -1.0 : 0.0;
            }
        }
        return (-value - 1.0);
    }

    // Purpose
    //   Enforce the upper limit on the sum of selected lag coefficients.
    //
    // Called by
    //   - NLopt as the upper inequality in absolute_sum mode.
    //
    // Inputs and requirements
    //   - func_data points to the coefficient mask. grad is optional.
    //
    // Result and effects
    //   - The selected sum enters with a positive sign. Feasible points have values at or below
    //     zero.
    static double constraint_absolute_sum_upper(unsigned int n, const double *x, double *grad, void *func_data){
        // sum_i x_i <= 1
        ccount++;
        /*
        arma::uvec* y = static_cast<arma::uvec*>(func_data);
        arma::uvec temp;
        if(y)
        {
            temp = *y;
        }
        */
        const arma::uvec& temp = *static_cast<const arma::uvec*>(func_data);
        double value = 0.0;
        for(unsigned int i = 0; i < n; i++)
        {
            value += temp(i) * x[i];
        }
        if(grad){
            for(unsigned int i = 0; i < n; i++)
            {
                grad[i] = temp(i) > 0 ? 1.0 : 0.0;
            }
        }
        return (value - 1.0);
    }

    // Purpose
    //   Limit a smooth sum of positive parts of the selected lag coefficients.
    //
    // Called by
    //   - NLopt in soft constraint mode for the softplus and softclipping links.
    //
    // Inputs and requirements
    //   - func_data points to the coefficient mask. grad is optional.
    //
    // Result and effects
    //   - Returns the inequality value and fills the derivative when requested.
    static double constraint_soft(unsigned int n, const double *x, double *grad, void *func_data){
        // sum_i max(0, x_i) <= 1  with smooth Approximation
        ccount++;
        /*
        arma::uvec* y = static_cast<arma::uvec*>(func_data);
        arma::uvec mask;
        if(y) mask = *y;
        */
        const arma::uvec& mask = *static_cast<const arma::uvec*>(func_data);
        const double eps = 1e-8; // smoothing parameter
        double value = 0.0;

        // compute value = sum mask(i) * (x_i + sqrt(x_i^2 + eps)) / 2
        for(unsigned int i = 0; i < n; ++i){
            if(mask(i) > 0){
                double xi = x[i];
                double s = std::sqrt(xi*xi + eps);
                double term = 0.5 * (xi + s);
                value += term;
            }
        }

        if(grad){
            // derivative of 0.5*(x + sqrt(x^2+eps)) w.r.t x is 0.5*(1 + x / sqrt(x^2+eps))
            for(unsigned int i = 0; i < n; ++i){
                if(mask(i) > 0){
                    double xi = x[i];
                    double s = std::sqrt(xi*xi + eps);
                    grad[i] = 0.5 * (1.0 + xi / s);
                } else {
                    grad[i] = 0.0;
                }
            }
        }
        return (value - 1.0);
    }
};

// Purpose
//   Run R's optim backend through roptim with the common model objective.
//
// Called by
//   - FittingObject::create() when the selected method is optim.
//
// Inputs and requirements
//   - The family controls whether coefficients are bounded below by zero.
//
// Result and effects
//   - Uses L-BFGS-B for non-negative coefficients and BFGS otherwise.
//   - Returns coefficients and records optimizer status and timing.
class optim : public FittingObject {
    Roptim<optim_model> opt;
    optim_model to_optimize;
    const bool fisher_scaling;

    // Purpose
    //   Use the expected information at the feasible start to scale the optimizer's steps.
    //
    // Called by
    //   - fit() after computing the initial information for the current model component.
    //
    // Inputs and requirements
    //   - start holds feasible model coefficients and the objective has positive fnscale.
    //
    // Result and effects
    //   - For BFGS, stores the affine transform and sets start to zero in its coordinates.
    //   - For bounded fits or when the dense transform fails, sets roptim's diagonal scale
    //     when usable. Otherwise, roptim uses its default unit scale.
    void scale_parameters(arma::vec &start)
    {
        // A DGLM can reuse this optimizer at different starts and dispersions.
        to_optimize.fisher_transform.reset();
        to_optimize.fisher_origin.reset();
        opt.control.parscale.reset();

        const auto &information = to_optimize.information;
        const double objective_scale = std::sqrt(opt.control.fnscale);
        arma::mat upper;
        // The information is symmetric up to rounding in the weighted products.
        if (!to_optimize.family->only_positive_parameters && information.is_finite() &&
            arma::chol(upper, arma::symmatu(information)) &&
            arma::rcond(arma::trimatu(upper)) > std::sqrt(std::numeric_limits<double>::epsilon())) {
            // With information = U^T U, solve U * transform = sqrt(fnscale) * I.
            // This makes the starting expected curvature of the scaled objective the identity.
            arma::mat transform;
            if (arma::solve(transform, arma::trimatu(upper),
                            objective_scale * arma::eye(upper.n_rows, upper.n_cols), arma::solve_opts::no_approx) &&
                transform.is_finite() && arma::all(transform.diag() > 0.0)) {
                to_optimize.fisher_transform = std::move(transform);
                to_optimize.fisher_origin = start;
                start.zeros();
                return;
            }
        }

        const arma::vec diagonal = information.diag();
        if (diagonal.is_finite() && arma::all(diagonal > 0.0)) {
            arma::vec parscale = objective_scale / arma::sqrt(diagonal);
            if (parscale.is_finite() && arma::all(parscale > 0.0) &&
                arma::vec(start / parscale).is_finite()) {
                opt.control.parscale = std::move(parscale);
            }
        }
    }

    public:
    // Configure R's optim for observations `ts` and the supplied model state.
    // `model_orders`, `design`, `fam`, and `W_ma` define the objective. `control` sets the
    // algorithm and stopping criteria.
    optim(const arma::mat &ts, const Orders *model_orders, Design *design, Family *fam,
          Neighborhood *W_ma, const Rcpp::List control)
        : FittingObject("optim", fam->only_positive_parameters ? "L-BFGS-B" : "BFGS"),
          to_optimize(ts, model_orders, design, fam, W_ma, Rf_isString(control["parameter_init"])),
          fisher_scaling(control.containsElementNamed("fisher_scaling") && Rcpp::as<bool>(control["fisher_scaling"]))
    {
        if(fam->only_positive_parameters)
        {
            opt.set_method("L-BFGS-B");
            opt.set_lower(arma::zeros(model_orders->n_param));
            Rcpp::IntegerVector lmm = control["lmm"];
            Rcpp::NumericVector factr = control["factr"];
            Rcpp::NumericVector pgtol = control["pgtol"];

            opt.control.lmm = lmm[0];
            opt.control.factr = factr[0];
            opt.control.pgtol = pgtol[0];
        } 
        else 
        {
            opt.set_method("BFGS");
            Rcpp::NumericVector abstol = control["abstol"];
            Rcpp::NumericVector reltol = control["reltol"];

            opt.control.abstol = abstol[0];
            opt.control.reltol = reltol[0];
        }
        Rcpp::IntegerVector trace = control["trace"];
        Rcpp::NumericVector fnscale = control["fnscale"];
        Rcpp::IntegerVector maxit = control["maxit"];

        opt.control.trace = trace[0];
        opt.control.fnscale = fnscale[0];
        opt.control.maxit = maxit[0];
        opt.set_hessian(false);
    }
    // Fit with R's optim from `start_value` using all effective time points.
    arma::vec fit(arma::vec start_value) override
    {
        return fit(start_value, to_optimize.orders->n_obs_effective);
    }

    // Fit with R's optim from `start_value` using the last `n_obs` effective time points.
    arma::vec fit(arma::vec start_value, const unsigned int &n_obs) override
    {
        to_optimize.n_obs = n_obs;
        to_optimize.prepare_start(start_value);
        const bool use_fisher_scaling = fisher_scaling && opt.control.fnscale > 0.0;
        auto start_time = std::chrono::high_resolution_clock::now();
        to_optimize.set_infeasible_value(start_value, use_fisher_scaling);
        start_vector = start_value;
        if (use_fisher_scaling) {
            scale_parameters(start_value);
        } else {
            // With scaling disabled, continue timing just the optimizer call.
            start_time = std::chrono::high_resolution_clock::now();
        }

        to_optimize.callback_error = nullptr;
        opt.minimize(to_optimize, start_value);
        if (to_optimize.callback_error) {
            std::rethrow_exception(to_optimize.callback_error);
        }
        auto stop_time = std::chrono::high_resolution_clock::now();

        auto duration = std::chrono::duration_cast<std::chrono::milliseconds>(stop_time - start_time);
        fitting_time = duration.count();

        converged = (opt.convergence() == 0); // 0 means convergence in roptim
        convergence_code = opt.convergence();
        message = opt.message();
        fcounter = opt.fncount();
        grcounter = opt.grcount();
        info_counter = use_fisher_scaling ? 1 : 0;

        arma::vec estimate = opt.par();
        if (!to_optimize.fisher_transform.is_empty()) {
            estimate = to_optimize.model_parameters(estimate);
        }
        to_optimize.check_result(estimate);
        return estimate;
    };
};

// Purpose
//   Select the optimizer for the current fit component.
//
// Called by
//   - glmstarma_cpp() and dglmstarma_cpp(), including the DGLM fits to pseudo-observations.
//
// Inputs and requirements
//   - Observations, design, orders, weights and family must describe the same component.
//   - control holds the resolved method, constraints and stopping settings.
//
// Result and effects
//   - Returns an owning pointer. The fit entry point adopts it in a unique_ptr.
FittingObject * FittingObject::create(const arma::mat &ts, Design * model_design, Orders * orders, CovariateList * covariates, Neighborhood * W_ma, Family * fam, const Rcpp::List &control)
{
    std::string method = Rcpp::as<std::string>(control["method"]);
    if(method == "nloptr"){
        return new nloptr(ts, orders, model_design, fam, W_ma, control);
    } 
    else {
        return new optim(ts, orders, model_design, fam, W_ma, control);
    }
}
