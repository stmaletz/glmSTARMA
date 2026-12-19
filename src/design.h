/*
-----------------------------------------------------------------------------
    File: design.h
    Purpose: Build the model design and propagate fitted links and derivatives
    Author: Steffen Maletz
    Last modified: 2026-12-19
-----------------------------------------------------------------------------
*/

#ifndef DESIGN_H
#define DESIGN_H

// Bei Update des link_designs fixe Startwerte beachten

/*
    Class to store the design matrix and related link values of the model
    If regression on past values of the feedback is included, some columns of
        the design matrix need to be updated in each iteration of the fitting process.
    The columns corresponding to the intercept(s), past observations of the time series
        and covariates remain constant throughout the fitting process.
    Contains functions to update the design matrix and link values accordingly
    Static function is provided to update derivative matrices for score test calculations
*/

class Design
{
    arma::mat derivative_link;
    arma::mat feedback_parameters;

    public:
    arma::mat transformed_link_values;
    arma::mat link_vals;
    arma::mat design_matrix;

    // Purpose
    //   Allocate the model design and seed its link history.
    //
    // Called by
    //   - glmstarma_cpp() and dglmstarma_cpp() before evaluating model coefficients.
    //
    // Inputs and requirements
    //   - ts and covariates share locations and time points. orders gives the effective window.
    //   - The weight objects and family provide the transformations for the model terms.
    //
    // Result and effects
    //   - Populates the intercept and fixed columns and initializes the histories used during
    //     fitting.
    Design(const arma::mat &ts, const CovariateList * covariates, const arma::mat &link_values, 
           const Orders * orders, const Family * fam, Neighborhood * W_ar, Neighborhood * W_ma, Neighborhood * W_covariates)
    {
        const arma::uword design_rows = checked_matrix_elements(ts.n_rows, orders->n_obs_effective, "Design row count");
        checked_matrix_elements(design_rows, orders->n_param, "Design matrix");
        checked_matrix_elements(orders->n_param, orders->n_param, "Information matrix");
        link_vals = arma::mat(ts.n_rows, orders->n_obs_effective + orders->max_time_lag, arma::fill::zeros);
        transformed_link_values = arma::mat(ts.n_rows, orders->n_obs_effective + orders->max_time_lag, arma::fill::zeros);
        design_matrix = arma::mat(design_rows, orders->n_param);
        // Intercept
        if(orders->intercepts_equal){
            design_matrix.col(orders->n_param_ma) = arma::ones<arma::vec>(design_matrix.n_rows);
        } else {
            arma::mat identity = arma::eye(ts.n_rows, ts.n_rows);
            for(unsigned int i = 0; i < orders->n_obs_effective; i++){
                check_interrupt_periodically(i);
                design_matrix.submat(i * ts.n_rows, orders->n_param_ma,
                                     (i + 1) * ts.n_rows - 1,
                                     orders->n_param_ma + ts.n_rows - 1) = identity;
            }
        }
        // Covariates are fixed across refits of the same time window.
        if(orders->n_param_cov > 0)
        {
            covariates->fill_design_matrix(design_matrix.tail_cols(orders->n_param_cov),
                                           orders->covariate_orders, *W_covariates);
        }
        update_observations(ts, link_values, *orders, *fam, W_ar);
    };

    // Purpose
    //   Refresh the autoregressive predictors and initial link history for a design.
    //
    // Called by
    //   - The Design constructor and dglmstarma_cpp() when reusing the dispersion design for new
    //     pseudo-observations.
    //
    // Inputs and requirements
    //   - ts matches the existing design dimensions. initial_links supplies the lag history.
    //
    // Result and effects
    //   - Replaces the past-observation columns and initialization columns. Covariate and intercept
    //     columns stay in place.
    void update_observations(const arma::mat &ts, const arma::mat &initial_links,
                             const Orders &orders, const Family &family, const Neighborhood *weights)
    {
        if (orders.n_param_ar > 0) {
            const arma::mat transformed_obs = family.observation_trafo(ts);
            arma::uword col_index = orders.n_param_ma + orders.n_param_intercept;
            for (arma::uword i = 0; i < orders.autoregressive_orders.n_cols; ++i) {
                const auto first = orders.max_time_lag - orders.ar_time_lags(i);
                const arma::mat lagged = transformed_obs.cols(first, first + orders.n_obs_effective - 1);
                const arma::uvec spatial_orders = arma::find(orders.autoregressive_orders.col(i));
                for (arma::uword order : spatial_orders) {
                    design_matrix.col(col_index++) = arma::vectorise(weights->multiply_with_x(order, lagged));
                }
            }
        }
        // The next evaluation overwrites the effective link and feedback columns.
        transformed_link_values.head_cols(orders.max_time_lag) = family.link_trafo(initial_links);
        link_vals.head_cols(orders.max_time_lag) = initial_links;
    }

    // Purpose
    //   Prepare the coefficient-weighted matrices for propagating feedback derivatives.
    //
    // Called by
    //   - Model::update_fit_links() before evaluating links at a new coefficient vector.
    //
    // Inputs and requirements
    //   - param begins with the active feedback coefficients in the order stored by orders.
    //
    // Result and effects
    //   - Reuses the feedback buffer and updates the coefficient-weighted matrices in weights.
    void set_feedback_weights(const arma::vec &param, const Orders &orders, Neighborhood &weights)
    {
        // Only the leading feedback coefficients enter these spatial matrices.
        feedback_parameters.zeros(orders.moving_average_orders.n_rows, orders.moving_average_orders.n_cols);
        feedback_parameters.elem(orders.which_moving_average_orders) = param.head(orders.n_param_ma);
        weights.set_parameter_matrices(feedback_parameters);
    }

    // Purpose
    //   Evaluate fitted links and update the design columns that depend on feedback.
    //
    // Called by
    //   - Model::update_fit_links() from the optimizer and backtracking paths.
    //   - glmstarma_cpp() and dglmstarma_cpp() when evaluating accepted coefficients.
    //
    // Inputs and requirements
    //   - param follows the design column order. In a feedback model, the initial link history is
    //     already populated.
    //
    // Result and effects
    //   - Updates link_vals and any feedback columns. Returns the effective links stacked by time.
    arma::vec update_design(const arma::vec &param, const Orders * orders, const Family * fam, Neighborhood * W_ma)
    {
        if(orders->n_param_ma > 0){
            arma::vec link_temp(transformed_link_values.n_rows);
            for(unsigned int t = orders->max_time_lag; t < transformed_link_values.n_cols; t++)
            {
                check_interrupt_periodically(t - orders->max_time_lag);
                unsigned int col_index = 0;
                unsigned int t_rows = t - orders->max_time_lag;
                for(unsigned int i = 0; i < orders->moving_average_orders.n_cols; i++)
                {
                    for(unsigned int o : orders->active_ma_spatial_orders[i])
                    {
                        design_matrix.submat(t_rows * transformed_link_values.n_rows, col_index, (t_rows + 1) * transformed_link_values.n_rows - 1, col_index) = W_ma->multiply_with_x(o, transformed_link_values.col(t - orders->ma_time_lags(i)));
                        col_index++;
                    }
                }
                link_temp = design_matrix.rows(t_rows * transformed_link_values.n_rows, (t_rows + 1) * transformed_link_values.n_rows - 1) * param;
                link_vals.col(t) = link_temp;
                transformed_link_values.col(t) = fam->link_trafo( link_temp );
            }
            // The recursion already computed the effective link values in time order.
            return arma::vectorise(link_vals.tail_cols(orders->n_obs_effective));
        }
        arma::vec fitted_link = design_matrix * param;
        link_vals.tail_cols(orders->n_obs_effective) =
            arma::reshape(fitted_link, link_vals.n_rows, orders->n_obs_effective);
        return fitted_link;
    };
    const arma::mat &derivatives() const
    {
        // Without feedback, the link derivatives are exactly the design columns.
        return derivative_link.is_empty() ? design_matrix : derivative_link;
    }

    // Purpose
    //   Propagate the derivative of each fitted link through the feedback lags.
    //
    // Called by
    //   - Model::log_likelihood() when the score or information matrix is requested.
    //
    // Inputs and requirements
    //   - The design and coefficient-weighted feedback matrices represent the same trial
    //     coefficients.
    //   - The family supplies the slope for nonlinear feedback transformations.
    //
    // Result and effects
    //   - Reads the design columns and updates the link derivative buffer when feedback is present.
    void update_derivative(const Orders * orders, Neighborhood * W_ma, const Family * family)
    {
        if(orders->n_param_ma > 0)
        {
            unsigned int n_obs = orders->n_obs_effective + orders->max_time_lag;
            unsigned int dim = transformed_link_values.n_rows;
            unsigned int t_index;
            bool changed_temp_mat = false;

            derivative_link = design_matrix;
            arma::mat temp_mat(dim, orders->n_param);

            for(unsigned int t = orders->max_time_lag; t < n_obs; t++)
            {
                check_interrupt_periodically(t - orders->max_time_lag);
                temp_mat.zeros();
                t_index = t - orders->max_time_lag;
                changed_temp_mat = false;
                for(unsigned int i = 0; i < orders->moving_average_orders.n_cols; i++)
                {
                    const unsigned int t_lagged = t - orders->ma_time_lags(i);
                    if(t_lagged >= orders->max_time_lag)
                    {
                        changed_temp_mat = true;
                        const unsigned int lagged_index = t_lagged - orders->max_time_lag;
                        if(family->identity_link_trafo)
                        {
                            temp_mat += W_ma->multiply_param_with_x(i, derivative_link.rows(lagged_index * dim, (lagged_index + 1) * dim - 1));
                        } else {
                            arma::mat temp = derivative_link.rows(lagged_index * dim, (lagged_index + 1) * dim - 1);
                            temp.each_col() %= family->derivative_link_trafo(link_vals.col(t_lagged));
                            temp_mat += W_ma->multiply_param_with_x(i, temp);
                        }
                    }
                }
                if(changed_temp_mat)
                {
                    derivative_link.rows(t_index * dim, (t_index + 1) * dim - 1) += temp_mat;
                }
            }
        }
    };
    // Purpose
    //   Propagate feedback derivatives in a caller-supplied matrix.
    // Intended use
    //   - Reserved for a future package extension with externally stored derivatives.
    // Inputs and requirements
    //   - deriv contains direct derivatives. link_vals holds the matching fitted history.
    //   - W_ma, orders and family describe the coefficient-weighted recursion.
    // Result and effects
    //   - Adds lagged derivative contributions to deriv in place.
    /*
    static void update_derivative_extern(arma::mat &deriv, const Orders * orders, Neighborhood * W_ma, const Family * family, const unsigned int &dim, const arma::mat &link_vals)
    {
        if(orders->n_param_ma > 0)
        {
            unsigned int n_obs = orders->n_obs_effective + orders->max_time_lag;
            unsigned int t_index;
            bool changed_temp_mat = false;
            arma::mat temp_mat(dim, deriv.n_cols);

            for(unsigned int t = orders->max_time_lag; t < n_obs; t++)
            {
                check_interrupt_periodically(t - orders->max_time_lag);
                temp_mat.zeros();
                t_index = t - orders->max_time_lag;
                changed_temp_mat = false;
                for(unsigned int i = 0; i < orders->moving_average_orders.n_cols; i++)
                {
                    const unsigned int t_lagged = t - orders->ma_time_lags(i);
                    if(t_lagged >= orders->max_time_lag)
                    {
                        changed_temp_mat = true;
                        const unsigned int lagged_index = t_lagged - orders->max_time_lag;
                        if(family->identity_link_trafo)
                        {
                            temp_mat += W_ma->multiply_param_with_x(i, deriv.rows(lagged_index * dim, (lagged_index + 1) * dim - 1));
                        } else {
                            arma::mat temp = deriv.rows(lagged_index * dim, (lagged_index + 1) * dim - 1);
                            temp.each_col() %= family->derivative_link_trafo(link_vals.col(t_lagged));
                            temp_mat += W_ma->multiply_param_with_x(i, temp);
                        }
                    }
                }
                if(changed_temp_mat)
                {
                    deriv.rows(t_index * dim, (t_index + 1) * dim - 1) += temp_mat;
                }
            }
        }
    };
    */
    // Destroy the Design object.
    ~Design() = default;
};

#endif

