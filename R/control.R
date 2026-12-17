# -----------------------------------------------------------------------------
# File: control.R
# Purpose: Resolve and validate controls for model fitting and simulation
# Author: Steffen Maletz
# Last modified: 2026-12-17
# -----------------------------------------------------------------------------

#' Collect the controls passed through the model entry point
#'
#' @details
#' **Callers**
#'
#' - glmstarma(), dglmstarma(), glmstarma.sim() and dglmstarma.sim() before calling C++.
#'
#' **Contract**
#'
#' - The default-control path also recognizes the former positional control list.
#' @param constructor Public control function that supplies defaults and validates options.
#' @param control Explicit control list or the list captured by the entry point default.
#' @param dots Separately captured options when control was explicit. NULL selects the default-control path.
#' @return A named list created by the control function.
#' @noRd
resolve_control <- function(constructor, control, dots = NULL) {
    stopifnot("control must be a list" = is.list(control))
    default_control <- is.null(dots)
    if (default_control) {
        dots <- control
        control <- list()
    }
    dot_names <- names(dots) %||% rep.int("", length(dots))
    unnamed <- which(!nzchar(dot_names))
    if (length(unnamed)) {
        # Preserve a control list passed in its former position.
        if (!default_control || length(unnamed) != 1L || !is.list(dots[[unnamed]])) {
            stop("Control options supplied through '...' must be named.", call. = FALSE)
        }
        control <- dots[[unnamed]]
        dots <- dots[-unnamed]
    }
    unknown <- setdiff(names(dots), names(formals(constructor)))
    if (length(unknown)) {
        stop(sprintf("Unknown control options in '...': %s.", paste(unknown, collapse = ", ")),
             call. = FALSE)
    }
    do.call(constructor, c(control, dots))
}

#' Validate named logical control switches
#'
#' @details
#' **Callers**
#'
#' - The two fit-control constructors and glmstarma_sim.control().
#' @param ... Named options, each required to be a single non-missing logical value.
#' @return Invisibly NULL on success.
#' @noRd
check_logical_controls <- function(...) {
    controls <- list(...)
    for (name in names(controls)) {
        x <- controls[[name]]
        if (!is.logical(x) || !is.null(dim(x)) || length(x) != 1L || is.na(x)) {
            stop(sprintf("'%s' must be a single non-missing logical value.", name), call. = FALSE)
        }
    }
}

#' Validate an individual numeric control value
#'
#' @details
#' **Callers**
#'
#' - check_optimizer_controls() for shared optimizer checks.
#' - Simulation and DGLM control constructors for their own numeric options.
#' @param x Control value.
#' @param name Name used in the error message.
#' @param allow_infinite Whether an infinite scalar can be used as a limit.
#' @return Invisibly NULL on success.
#' @noRd
check_numeric_control <- function(x, name, allow_infinite = FALSE) {
    if (!is_numeric_scalar(x) || (!allow_infinite && !is.finite(x))) {
        requirement <- if (allow_infinite) "non-missing" else "finite"
        stop(sprintf("'%s' must be a single %s numeric value.", name, requirement), call. = FALSE)
    }
}

#' Validate options shared by the GLM and DGLM optimizers
#'
#' @details
#' **Callers**
#'
#' - glmstarma.control() and dglmstarma.control() before assembling the native control list.
#' @param maxit Iteration or evaluation limit.
#' @param trace Optimizer trace level.
#' @param lmm Size of the limited-memory history.
#' @param abstol Absolute stopping tolerance.
#' @param ... Additional named numeric options that must be finite scalars.
#' @return Invisibly NULL on success.
#' @noRd
check_optimizer_controls <- function(maxit, trace, lmm, abstol, ...) {
    check_integer_scalar(maxit, "maxit")
    check_integer_scalar(trace, "trace")
    check_integer_scalar(lmm, "lmm", minimum = 1)
    check_numeric_control(abstol, "abstol", allow_infinite = TRUE)
    controls <- list(...)
    for (name in names(controls)) {
        check_numeric_control(controls[[name]], name)
    }
}


#' @rdname glmstarma_sim.control
#' @title Control Parameters for Simulation of \code{glmstarma} Models
#' @description List of control parameters for \code{glmstarma.sim} and \code{dglmstarma.sim}.
#' @param return_burn_in Logical; if \code{TRUE}, include the burn-in period in the returned simulated data. Default is \code{FALSE}.
#' @param init_link Character or matrix. Method to initialize first link values in the burn-in period. See details.
#' @param use_sparsity Logical; whether to use sparse matrices for the neighborhood matrices.
#' @param sparsity_threshold Numeric in \eqn{[0, 1]}. Threshold for proportion of non-zero elements for considering neighborhood matrices as sparse (default: \code{2/3}).
#' @param dispersion_constant Numeric constant that is added to the pseudo observations in the dispersion model with a log-link to avoid numerical issues.
#'
#' @details
#' With \code{init_link = "parameter"}, initial mean-model link values are calculated from the model parameters, ignoring covariates.
#' To supply initial mean-model link values, use a finite numeric matrix with one row per location and one column per maximum active time lag.
#' In \code{dglmstarma.sim}, the number of columns is the larger of the mean and dispersion models' maximum time lags. A model without active lags requires zero columns.
#'
#' @return A named list of control parameters
#'
#' @seealso \code{\link{glmstarma.sim}}, \code{\link{dglmstarma.sim}}, \code{\link{glmstarma.control}}
#' @export
glmstarma_sim.control <- function(return_burn_in = FALSE, init_link = "parameter", use_sparsity = TRUE, sparsity_threshold = 2 / 3, dispersion_constant = 1){
    check_logical_controls(return_burn_in = return_burn_in, use_sparsity = use_sparsity)
    check_numeric_control(sparsity_threshold, "sparsity_threshold")
    check_numeric_control(dispersion_constant, "dispersion_constant")
    stopifnot("'dispersion_constant' must be numeric and non-negative" = is.numeric(dispersion_constant) && dispersion_constant >= 0)
    if (is.matrix(init_link)) {
        if (!is.numeric(init_link) || any(!is.finite(init_link))) {
            stop("'init_link' must be a finite numeric matrix.", call. = FALSE)
        }
    } else if (!is.character(init_link) || !is.null(dim(init_link)) || !isTRUE(init_link == "parameter")) {
        stop("'init_link' must be 'parameter' or a finite numeric matrix.", call. = FALSE)
    }
    stopifnot("'sparsity_threshold' must be a numeric between 0 and 1" = is.numeric(sparsity_threshold) && sparsity_threshold >= 0 && sparsity_threshold <= 1)
    return(list(return_burn_in = return_burn_in, init_link = init_link, use_sparsity = use_sparsity, sparsity_threshold = sparsity_threshold, dispersion_constant = dispersion_constant))
}


#' @rdname glmstarma.control
#' @title Control Parameters for \code{glmstarma} Fitting
#' @description List of control parameters to be passed as an an argument to \code{glmstarma}.
#' @param parameter_init Character or list. Start values for parameter estimation. See details.
#' @param init_link Character or matrix, specifing how to initialize the linear process of the mean model, if regression on the feedback process is included.
#' * \code{"first_obs"}: Use the first (transformed) observed values at each location.
#' * \code{"mean"}: Use the mean of the (transformed) observed values at each location.
#' * \code{"transformed_mean"}: Calculates the mean of the obsverved values at each location and transforms it by the link function.
#' * \code{"parameter"}: Use the mean of the starting intercepts divided by one minus the sum of the starting autoregressive and feedback coefficients, repeated over locations and initial time points.
#' * \code{"zero"}: Use zero as initial value.
#' * (numeric matrix) specifying starting values (rows = location, columns = time, must match maximum temporal order of model)
#' @param dispersion_est_type Character. Estimation of global dispersion parameter either based on deviance (\code{"deviance"}) or pearson residuals (\code{"pearson"}), if applicable.
#' @param use_sparsity Logical; whether to use sparse matrices for the neighborhood matrices.
#' @param sparsity_threshold Numeric in \eqn{[0, 1]}. Threshold for proportion of non-zero elements for considering neighborhood matrices as sparse (default: \code{2/3}).
#' @param method Character. Optimization method to be used. Options are:
#' * \code{"nloptr"} (requires \pkg{nloptr}, default),
#' * \code{"optim"} (base R \code{\link{optim}})
#' @param constrained Logical; whether to use parameter constraints ensuring a stationary solution. Only works with \code{method = "nloptr"}.
#' @param constraint_tol Numeric. Tolerance for constraint satisfaction.
#' @param constrain_method Character. Method for applying parameter constraints.
#' * \code{"sum_of_absolutes"}: Sum of absolute values of parameters is constrained
#' * \code{"absolute_sum"}: Absolute sum of parameters is constrained. (only intended for univariate models)
#' * \code{"soft"}: Constraints for \code{"softplus"} and \code{"softclipping"} link functions (not available for different link functions).
#' @param gradtol Numeric. Tolerance for gradient convergence. See details.
#' @param changetol Numeric. Tolerance for parameter change convergence. See details.
#' @param trace Integer. Level of tracing output. See details.
#' @param fnscale Numeric. Scaling factor for the objective function. See details.
#' @param maxit Integer. Maximum number of iterations. See details.
#' @param abstol Numeric. Absolute convergence tolerance. See details.
#' @param reltol Numeric. Relative convergence tolerance. See details.
#' @param lmm Integer. Limited-memory BFGS parameter. See details.
#' @param factr Numeric. Factor for controlling the convergence tolerance. See details.
#' @param pgtol Numeric. Tolerance for projected gradient convergence. See details.
#' @param fisher_scaling Logical. Scale the coefficients using the expected Fisher information at the starting values. Applies to \code{method = "optim"} with positive \code{fnscale}. Defaults to \code{FALSE}.
#' @return A named list of control parameters
#' @details This function is called internally in \code{glmstarma} to validate control parameters in the \code{control} argument.
#'
#'
#' The arguments \code{constraint_tol}, \code{gradtol}, \code{changetol}, \code{trace}, \code{fnscale}, \code{maxit}, \code{abstol}, \code{reltol}, \code{lmm}, \code{factr}, and \code{pgtol} are passed to the optimization routines and control the convergence behavior and output.
#' Some of these arguments are not used by all optimization methods. 
#'
#' The \code{optim} method uses the L-BFGS-B algorithm when non-negative parameters are required, otherwise the BFGS algorithm is used. Stationarity constraints cannot be applied when using \code{optim}.
#' With \code{fisher_scaling = TRUE}, BFGS uses a Cholesky factor of the information matrix when suitable and falls back to its diagonal. L-BFGS-B uses the diagonal to preserve coefficient bounds. If the diagonal cannot be used for scaling, the default coefficient scale applies.
#'
#' Only if \code{method = "nloptr"} stationarity constraints are supported, and the specified \code{constrain_method} is applied. For optimization we use the SLSQP routine. The constraints implied by \code{constrain_method} are given by:
#' * \code{"sum_of_absolutes"}: \deqn{\sum_{i = 1}^q\sum_{\ell = 0}^{a_i} | \alpha_{i\ell} | + \sum_{j = 1}^r \sum_{\ell = 0}^{b_j} | \beta_{j\ell} | \leq 1}
#' * \code{"absolute_sum"}: \deqn{\left|\sum_{i = 1}^q\sum_{\ell = 0}^{a_i}  \alpha_{i\ell}  + \sum_{j = 1}^r \sum_{\ell = 0}^{b_j}  \beta_{j\ell} \right| \leq 1}
#' * \code{"soft"}: \deqn{\sum_{i = 1}^q\sum_{\ell = 0}^{a_i}  \max \lbrace 0, \alpha_{i\ell} \rbrace  + \sum_{j = 1}^r \sum_{\ell = 0}^{b_j}  \max\lbrace0, \beta_{j\ell}\rbrace \leq 1} and \deqn{\sum_{i = 1}^q\sum_{\ell = 0}^{a_i} | \alpha_{i\ell} | < 1}
#' 
#' Start values for the optimization can be provided as a named list via \code{parameter_init} or as a character. If a named list is provided, these must match the model orders, see \code{\link{glmstarma.sim}}. Otherwise, \code{parameter_init} must be one of the following:
#' * \code{"zero"}: All parameters initialized to (near) zero. If parameters must be non-negative a small value within the feasible region is used.
#' * \code{"random"}: All parameters initialized to random values in the stationary region of the model.
#'
#' In case of a negative binomial family, the global dispersion parameter is always estimated using dispersion_est_type = "pearson". It corresponds to the shape parameter of the negative binomial distribution.
#'
#' @seealso \code{\link{glmstarma}}, \code{\link[nloptr]{nloptr}}, \code{\link{optim}}
#' @examples
#' \donttest{
#' dat <- load_data("chickenpox", directory = tempdir())
#' chickenpox <- dat$chickenpox
#' population_hungary <- dat$population_hungary
#' W_hungary <- dat$W_hungary
#'
#' model_autoregressive <- list(past_obs = rep(1, 7))
#' glmstarma(chickenpox, model_autoregressive, W_hungary, family = vpoisson("log"), 
#'           control = list(parameter_init = "random", init_link = "mean"))
#' }
#' @export
glmstarma.control <- function(parameter_init = "zero", init_link = "first_obs", dispersion_est_type = "deviance", use_sparsity = TRUE, sparsity_threshold = 2 / 3, 
                                method = "nloptr", constrained = TRUE, constraint_tol = 1e-8, constrain_method = "sum_of_absolutes", gradtol = sqrt(.Machine$double.eps), changetol = sqrt(.Machine$double.eps),
                                trace = 0L, fnscale = 1.0, maxit = 10000L, abstol = -Inf, reltol = sqrt(.Machine$double.eps), lmm = 5, factr = 1e7, pgtol = 0.0,
                                fisher_scaling = FALSE){
    check_logical_controls(use_sparsity = use_sparsity, constrained = constrained,
                           fisher_scaling = fisher_scaling)
    check_optimizer_controls(maxit, trace, lmm, abstol, sparsity_threshold = sparsity_threshold,
                             constraint_tol = constraint_tol, gradtol = gradtol, changetol = changetol,
                             fnscale = fnscale, reltol = reltol, factr = factr, pgtol = pgtol)
    if(is.character(parameter_init)){
        parameter_init <- match.arg(parameter_init, c("zero", "random"))
    } else {
        stopifnot("If not automatically chosen, parameters must be submitted as list" = is.list(parameter_init))
    }
    constrain_method <- match.arg(constrain_method, c("sum_of_absolutes", "absolute_sum", "soft"))
    if(is.character(init_link) && is.null(dim(init_link))){
        init_link <- match.arg(init_link, c("first_obs", "mean", "transformed_mean", "parameter", "zero"))
    } else {
        stopifnot("init_link has to be a character or a matrix" = is.matrix(init_link))
    }

    dispersion_est_type <- match.arg(dispersion_est_type, c("deviance", "pearson"))
    method <- match.arg(method, c("nloptr", "optim"))
    return(list(constrained = constrained, constraint_tol = constraint_tol, constrain_method = constrain_method, 
                parameter_init = parameter_init, init_link = init_link, 
                use_sparsity = use_sparsity, sparsity_threshold = sparsity_threshold, 
                method = method, trace = trace, gradtol = gradtol, 
                changetol = changetol, fnscale = fnscale, maxit = maxit, 
                abstol = abstol, reltol = reltol, lmm = lmm, factr = factr, 
                pgtol = pgtol, dispersion_est_type = dispersion_est_type,
                fisher_scaling = fisher_scaling))
}


#' @rdname dglmstarma.control
#' @title Control Parameters for \code{dglmstarma} Fitting
#' @description List of control parameters to be passed as an an argument to \code{dglmstarma}.
#' @param dispersion_constant Numeric constant, that is used transform the pseudo observations in the dispersion model with a log-link to avoid numerical issues. See details.
#' @param parameter_init Character or list. Start values for parameter estimation. See details.
#' @param parameter_init_dispersion Character or list. Start values for dispersion parameter estimation. See details.
#' @param use_sparsity Logical; whether to use sparse matrices for the neighborhood matrices.
#' @param sparsity_threshold Numeric in \eqn{[0, 1]}. Threshold for proportion of non-zero elements for considering neighborhood matrices as sparse (default: \code{2/3}).
#' @param init_link Character or matrix, specifing how to initialize the linear process of the mean model, if regression on the feedback process is included.
#' * \code{"first_obs"}: Use the first (transformed) observed values at each location.
#' * \code{"mean"}: Use the mean of the (transformed) observed values at each location.
#' * \code{"transformed_mean"}: Calculates the mean of the obsverved values at each location and transforms it by the link function.
#' * \code{"zero"}: Use zero as initial value.
#' * (numeric matrix) specifying starting values (rows = location, columns = time, must match maximum temporal order of model)
#' @param init_dispersion Character or matrix, specifing how to initialize the linear process of the dispersion model, if feedback mechanism is included in the dispersion model.
#' * \code{"first_obs"}: Use the first (transformed) values at each location.
#' * \code{"mean"}: Use the mean of the (transformed) values at each location.
#' * \code{"transformed_mean"}: Calculates the mean of the values at each location and transforms it by the link function.
#' * \code{"zero"}: Use zero as initial value.
#' * (numeric matrix) specifying starting values (rows = location, columns = time, must match maximum temporal order of the dispersion model)
#' @param print_progress Logical; whether to print progress information during fitting.
#' @param print_warnings Logical; whether to print warnings if convergence was not achieved (only applicable if \code{print_progress} is \code{TRUE}).
#' @param convergence_threshold Numeric. Convergence threshold for fitting procedure. See details.
#' @param max_fits Integer. Maximum number of fitting rounds after the initial mean and dispersion fits. See details.
#' @param use_fast_if_const_dispersion Logical; whether to use a faster fitting method if the dispersion model is constant, i.e. only an intercept model. See details.
#' @param use_backtracking Logical; whether to use backtracking line search when updating parameters in the fitting procedure. Default is \code{TRUE}. See details.
#' @param alpha_shrink Numeric; shrinkage factor for backtracking line search. Default is \code{0.5}.
#' @param alpha_start Numeric; initial step size for backtracking line search. Default is \code{1.0}.
#' @param min_alpha Numeric; minimum step size for backtracking line search. Default is \code{0.05}.
#' @param lower_dispersion Numeric. Lower bound for pseudo observations. See details.
#' @param upper_dispersion Numeric. Upper bound for pseudo observations. See details.
#' @param drop_max_mean_lag Logical; whether to drop the first \code{max_time_lag} observations of the mean model when fitting the dispersion model. Default is \code{TRUE} (recommended).
#' @param previous_param_as_start Logical; whether to use the parameter estimates of the previous fitting step as starting values for the next fitting step when iterating between fitting mean and dispersion model. If \code{FALSE}, the initial parameter values specified via \code{parameter_init} and \code{parameter_init_dispersion} are used for each fitting step. Default is \code{FALSE}.
#' @param method Character. Optimization method to be used. Options are:
#' * \code{"nloptr"} (requires \pkg{nloptr}, default),
#' * \code{"optim"} (base R \code{\link{optim}})
#' @param constrained_mean Logical; whether to use parameter constraints ensuring a stable solution. Only works with \code{method = "nloptr"}.
#' @param constrained_dispersion Logical; whether to use parameter constraints ensuring a stable solution for the dispersion model. Only works with \code{method = "nloptr"}.
#' @param constraint_tol Numeric. Tolerance for fulfilling constraint.
#' @param constrain_method_mean Character. Method for applying parameter constraints.
#' * \code{"sum_of_absolutes"}: Sum of absolute values of parameters is constrained
#' * \code{"absolute_sum"}: Absolute sum of parameters is constrained. (only intended for univariate models)
#' * \code{"soft"}: Constraints for \code{"softplus"} and \code{"softclipping"} link functions (not available for different link functions).
#' @param constrain_method_dispersion Character. Method for applying parameter constraints for the dispersion model.
#' * \code{"sum_of_absolutes"}: Sum of absolute values of parameters is constrained
#' * \code{"absolute_sum"}: Absolute sum of parameters is constrained. (only intended for univariate models)
#' @param gradtol Numeric. Tolerance for gradient convergence. See details.
#' @param changetol Numeric. Tolerance for parameter change convergence. See details.
#' @param trace Integer. Level of tracing output. See details.
#' @param fnscale Numeric. Scaling factor for the objective function. See details.
#' @param maxit Integer. Maximum number of iterations. See details.
#' @param abstol Numeric. Absolute convergence tolerance. See details.
#' @param reltol Numeric. Relative convergence tolerance. See details.
#' @param lmm Integer. Limited-memory BFGS parameter. See details.
#' @param factr Numeric. Factor for controlling the convergence tolerance. See details.
#' @param pgtol Numeric. Tolerance for projected gradient convergence. See details.
#' @param fisher_scaling Logical. Scale the coefficients using the expected Fisher information at the start of each mean or dispersion optimization. Applies to \code{method = "optim"} with positive \code{fnscale}. Defaults to \code{FALSE}.
#' @return A named list of control parameters
#' @details This function is called internally in \code{dglmstarma} to validate control parameters in the \code{control} argument.
#'
#' In case of a log-link for the dispersion model, the pseudo observations are transformed by \code{log(pseudo_obs + dispersion_constant)} to avoid numerical issues when fitting the dispersion model.
#'
#' The arguments \code{constraint_tol}, \code{gradtol}, \code{changetol}, \code{trace}, \code{fnscale}, \code{maxit}, \code{abstol}, \code{reltol}, \code{lmm}, \code{factr}, and \code{pgtol} are passed to the optimization routines and control the convergence behavior and output.
#' Some of these arguments are not used by all optimization methods. 
#'
#' Iteration between fitting the mean and dispersion model stops when relative change in log-likelihood or absolute change in parameters is below \code{convergence_threshold} or when \code{max_fits} is reached.
#' Rounds that update only one component also count toward \code{max_fits}. When a fit is reused, its estimates and log-likelihood are carried forward, with zero optimizer evaluations and missing starting values for that round.
#'
#' The \code{optim} method uses the L-BFGS-B algorithm when non-negative parameters are required, otherwise the BFGS algorithm is used. Stability constraints cannot be applied when using \code{optim}.
#' See \code{\link{glmstarma.control}} for how Fisher information is used to scale coefficients in BFGS and L-BFGS-B.
#'
#' Only if \code{method = "nloptr"} stability constraints are supported, and the specified \code{constrain_method} is applied. For optimization we use the SLSQP routine. The constraints implied by \code{constrain_method} are given by:
#' * \code{"sum_of_absolutes"}: \deqn{\sum_{i = 1}^q\sum_{\ell = 0}^{a_i} | \alpha_{i\ell} | + \sum_{j = 1}^r \sum_{\ell = 0}^{b_j} | \beta_{j\ell} | \leq 1}
#' * \code{"absolute_sum"}: \deqn{\left|\sum_{i = 1}^q\sum_{\ell = 0}^{a_i}  \alpha_{i\ell}  + \sum_{j = 1}^r \sum_{\ell = 0}^{b_j}  \beta_{j\ell} \right| \leq 1}
#' * \code{"soft"}: \deqn{\sum_{i = 1}^q\sum_{\ell = 0}^{a_i}  \max\lbrace0, \alpha_{i\ell}\rbrace  + \sum_{j = 1}^r \sum_{\ell = 0}^{b_j}  \max\lbrace0, \beta_{j\ell}\rbrace \leq 1} and \deqn{\sum_{i = 1}^q\sum_{\ell = 0}^{a_i} | \alpha_{i\ell} | < 1}
#'
#' To avoid numerical issues when fitting the dispersion model, the pseudo observations are clamped in between \code{lower_dispersion} and \code{upper_dispersion}.
#'
#' With an intercept-only dispersion model and \code{use_fast_if_const_dispersion = TRUE}, a moment estimator uses the pseudo-observations from the fitted time window of the mean model. For a common intercept, the sum of the pseudo-observations is divided by the number of fitted observations across all locations minus the number of mean coefficients. With location-specific intercepts, the degrees of freedom are divided equally across locations.
#' Note that this sets the dispersion_link to identity during fitting.
#'
#' If \code{use_backtracking = TRUE}, each line search compares the last accepted parameters with steps toward the optimizer proposal, holding the other model component and the time window fixed. The first optimized dispersion fit initializes this procedure.
#'
#' Start values for the optimization can be provided as a named list via \code{parameter_init} or as a character. If a named list is provided, these must match the model orders, see \code{\link{glmstarma.sim}}. Otherwise, \code{parameter_init} must be one of the following:
#' * \code{"zero"}: All parameters initialized to (near) zero. If parameters must be non-negative a small value within the feasible region is used.
#' * \code{"random"}: All parameters initialized to random values in the stationary region of the model.
#' @seealso \code{\link{dglmstarma}}, \code{\link[nloptr]{nloptr}}, \code{\link{optim}}
#' @examples
#' \donttest{
#' dat <- load_data("chickenpox", directory = tempdir())
#' chickenpox <- dat$chickenpox
#' population_hungary <- dat$population_hungary
#' W_hungary <- dat$W_hungary
#' mean_model <- list(past_obs = 1)
#' dispersion_model <- list(past_obs = 1)
#' dglmstarma(chickenpox, mean_model, dispersion_model, family = vquasipoisson("log"),
#'           dispersion_link = "log", W_hungary,
#'           control = list(parameter_init = "random", print_progress = FALSE))
#' }
#' @export
dglmstarma.control <- function(dispersion_constant = 1, parameter_init = "zero", parameter_init_dispersion = "zero",
                                use_sparsity = TRUE, sparsity_threshold = 2 / 3,
                                init_link = "first_obs", init_dispersion = "first_obs",
                                use_backtracking = TRUE, alpha_shrink = 0.5, alpha_start = 1.0, min_alpha = 0.05,
                                print_progress = TRUE, print_warnings = FALSE, convergence_threshold = 1e-6, max_fits = 50L, use_fast_if_const_dispersion = FALSE,
                                lower_dispersion = 1e-7, upper_dispersion = 1e6, drop_max_mean_lag = TRUE, previous_param_as_start = FALSE,
                                method = "nloptr", constrained_mean = TRUE, constrained_dispersion = TRUE, constraint_tol = 1e-8,
                                constrain_method_mean = "sum_of_absolutes", constrain_method_dispersion = "sum_of_absolutes", gradtol = sqrt(.Machine$double.eps), changetol = sqrt(.Machine$double.eps),
                                trace = 0L, fnscale = 1.0, maxit = 10000L, abstol = -Inf, reltol = sqrt(.Machine$double.eps), lmm = 5, factr = 1e7, pgtol = 0.0,
                                fisher_scaling = FALSE)
{
    check_logical_controls(use_sparsity = use_sparsity, use_backtracking = use_backtracking,
                           print_progress = print_progress, print_warnings = print_warnings,
                           use_fast_if_const_dispersion = use_fast_if_const_dispersion,
                           drop_max_mean_lag = drop_max_mean_lag, previous_param_as_start = previous_param_as_start,
                           constrained_mean = constrained_mean, constrained_dispersion = constrained_dispersion,
                           fisher_scaling = fisher_scaling)
    check_optimizer_controls(maxit, trace, lmm, abstol, sparsity_threshold = sparsity_threshold,
                             constraint_tol = constraint_tol, gradtol = gradtol, changetol = changetol,
                             fnscale = fnscale, reltol = reltol, factr = factr, pgtol = pgtol,
                             dispersion_constant = dispersion_constant, alpha_shrink = alpha_shrink,
                             alpha_start = alpha_start, min_alpha = min_alpha,
                             convergence_threshold = convergence_threshold, lower_dispersion = lower_dispersion)
    check_numeric_control(upper_dispersion, "upper_dispersion", allow_infinite = TRUE)
    check_integer_scalar(max_fits, "max_fits", minimum = 1, maximum = .Machine$integer.max - 1)
    stopifnot("'dispersion_constant' must be numeric and non-negative" = is.numeric(dispersion_constant) && dispersion_constant >= 0)
    if(is.character(parameter_init)){
        parameter_init <- match.arg(parameter_init, c("zero", "random")) # Evtl. noch andere Methoden ergaenzen
    } else {
        stopifnot("If not automatically chosen, parameters must be submitted as list" = is.list(parameter_init))
    }
    if(is.character(parameter_init_dispersion)){
        parameter_init_dispersion <- match.arg(parameter_init_dispersion, c("zero", "random")) # Evtl. noch andere Methoden ergaenzen
    } else {
        stopifnot("If not automatically chosen, parameters must be submitted as list" = is.list(parameter_init_dispersion))
    }
    constrain_method_mean <- match.arg(constrain_method_mean, c("sum_of_absolutes", "absolute_sum", "soft"))
    constrain_method_dispersion <- match.arg(constrain_method_dispersion, c("sum_of_absolutes", "absolute_sum"))
    if(is.character(init_link) && is.null(dim(init_link))){
        init_link <- match.arg(init_link, c("first_obs", "mean", "transformed_mean", "zero"))
    } else {
        stopifnot("init_link has to be a character or a matrix" = is.matrix(init_link))
    }
    if(is.character(init_dispersion) && is.null(dim(init_dispersion))){
        init_dispersion <- match.arg(init_dispersion, c("first_obs", "mean", "transformed_mean", "zero"))
    } else {
        stopifnot("init_dispersion has to be a character or a matrix" = is.matrix(init_dispersion))
    }
    method <- match.arg(method, c("nloptr", "optim"))

    stopifnot("'convergence_threshold' must be numeric and non-negative" = is.numeric(convergence_threshold) && convergence_threshold >= 0,
              "'lower_dispersion' must be numeric and non-negative" = is.numeric(lower_dispersion) && lower_dispersion >= 0,
              "'upper_dispersion' must be numeric and larger than 'lower_dispersion'" = is.numeric(upper_dispersion) && upper_dispersion > lower_dispersion,
              "'alpha_shrink', 'alpha_start', and 'min_alpha' must be numeric and positive" = is.numeric(alpha_shrink) && alpha_shrink > 0 && is.numeric(alpha_start) && alpha_start > 0 && is.numeric(min_alpha) && min_alpha > 0,
              "'alpha_shrink' must be less than 1" = alpha_shrink < 1,
              "'alpha_start' must be less than or equal to 1" = alpha_start <= 1,
              "'min_alpha' must be less than or equal to 'alpha_start'" = min_alpha <= alpha_start)

    return(list(dispersion_constant = dispersion_constant, parameter_init = parameter_init, parameter_init_dispersion = parameter_init_dispersion, use_sparsity = use_sparsity, sparsity_threshold = sparsity_threshold, use_backtracking = use_backtracking, alpha_shrink = alpha_shrink, alpha_start = alpha_start, min_alpha = min_alpha,
                                init_link = init_link, init_dispersion = init_dispersion, print_progress = print_progress, print_warnings = print_warnings, convergence_threshold = convergence_threshold, max_fits = max_fits, use_fast_if_const_dispersion = use_fast_if_const_dispersion,
                                lower_dispersion = lower_dispersion, upper_dispersion = upper_dispersion, drop_max_mean_lag = drop_max_mean_lag, previous_param_as_start = previous_param_as_start, method = method, constrained_mean = constrained_mean, constrained_dispersion = constrained_dispersion, constraint_tol = constraint_tol,
                                constrain_method_mean = constrain_method_mean, constrain_method_dispersion = constrain_method_dispersion, gradtol = gradtol, changetol = changetol, trace = trace, fnscale = fnscale, maxit = maxit, abstol = abstol,
                                reltol = reltol, lmm = lmm, factr = factr, pgtol = pgtol, fisher_scaling = fisher_scaling))
}
